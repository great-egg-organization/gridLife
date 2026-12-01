#pragma once

#include "simConstants.h"
#include <array>
#include <atomic>
#include <cstdint>
#include <immintrin.h>
#include <memory>
#include <mutex>
#include <random>
#include <utility>
#include <thread>
#include <vector>
#include <cassert>
#ifdef INTERACTIVE_SIM
#include <SFML/Graphics.hpp>
#include <SFML/Graphics/Shader.hpp>
#include <SFML/System.hpp>
#include <SFML/System/Vector2.hpp>
#endif
#include "sfmlProxyTypes.h"
#include "statistics.h"

enum class GrowDirection : char {
  FORWARD = 0,
  LEFT = 1,
  RIGHT = 2,
};

// if soil energy, soil organic matter and self energy all lie within the respective ranges,
// genome execution jumps to the response index (both on success and on failure of this gene)
struct StimulusResponse {
  float soilEnergyMin;
  float soilEnergyMax;
  float organicMatterMin;
  float organicMatterMax;
  float selfEnergyMin;
  float selfEnergyMax;
  int response;
};

struct Gen {
  CellType left;
  CellType right;
  int nextGenSuccess;
  int nextGenFail;
  GrowDirection growDirection;
  std::array<StimulusResponse, sc::GENOME_STIMULUS_RESPONSE_COUNT> stimulusResponses;
};

struct Genome {
  std::array<Gen, sc::GENOME_SIZE> genes;
};

// genomes live in fixed-size pages so element addresses stay stable while other
// threads append new genomes under genomeMutex
inline constexpr uint32_t GENOMES_PER_PAGE_BITS = 10;
inline constexpr uint32_t GENOMES_PER_PAGE = 1u << GENOMES_PER_PAGE_BITS;

struct GenomePage {
  std::array<Genome, GENOMES_PER_PAGE> genomes;
};

// per-cell genome state packed into 8 bytes so the whole grid state fits in one
// sequential array instead of two separate 4-byte-per-cell arrays
struct GenomeSlot {
  uint32_t genomeIdx;
  uint32_t nextGen;
};

// 32 cells
struct CellCluster {
  union {
    __m256 energy[4];
    float lEnergy[32];
  };
  union {
    __m256 newEnergy[4];
    float lnewEnergy[32];
  };
  union {
    __m256i type;
    CellType lType[32];
  };
  union {
    __m256i parent;
    char lParent[32];
  };
  union {
    __m256i energyDir;
    char lEnergyDir[32];
  };
  union {
    __m256i timeToLive[4];
    uint32_t lTimeToLive[32];
  };
  union {
    __m256 soilEnergy[4];
    float lSoilEnergy[32];
  };
  union {
    __m256 soilOrganicMatter[4];
    float lSoilOrganicMatter[32];
  };
  union {
    __m256i updated;
    char lUpdated[32];
  };
};

constexpr sf::Vector2i offsetFromBitmask(char bitmask) {
  constexpr auto hashmap = [] {
    constexpr size_t count = std::max(std::max(sc::ABOVEBIT, sc::BELOWBIT), std::max(sc::LEFTBIT, sc::RIGHTBIT)) + 1;
    std::array<sf::Vector2i, count> result{};
    result[sc::ABOVEBIT] = sf::Vector2i{0, 1};
    result[sc::BELOWBIT] = sf::Vector2i{0, -1};
    result[sc::LEFTBIT] = sf::Vector2i{-1, 0};
    result[sc::RIGHTBIT] = sf::Vector2i{1, 0};
    return result;
  }();

  assert(__builtin_popcount(bitmask) == 1);

  return hashmap[bitmask];
}

constexpr char oppositeDirectionBitmask(char bitmask) {
  constexpr auto hashmap = [] {
    constexpr size_t count = sc::ABOVEBIT + sc::BELOWBIT + sc::LEFTBIT + sc::RIGHTBIT + 1;
    std::array<char, count> result{};
    for (size_t i = 0; i < count; ++i) {
      if (i & sc::ABOVEBIT) {
        result[i] |= sc::BELOWBIT;
      }
      if (i & sc::BELOWBIT) {
        result[i] |= sc::ABOVEBIT;
      }
      if (i & sc::LEFTBIT) {
        result[i] |= sc::RIGHTBIT;
      }
      if (i & sc::RIGHTBIT) {
        result[i] |= sc::LEFTBIT;
      }
    }
    return result;
  }();

  return hashmap[bitmask];
}

constexpr char bitmaskFromOffset(sf::Vector2i offset) {
  if (offset.x == 0) {
    if (offset.y == 1) {
      return sc::ABOVEBIT;
    }
    if (offset.y == -1) {
      return sc::BELOWBIT;
    }
  }
  if (offset.y == 0) {
    if (offset.x == 1) {
      return sc::RIGHTBIT;
    }
    if (offset.x == -1) {
      return sc::LEFTBIT;
    }
  }

	assert(false);
	return 0;
}

sf::Vector2i wrapToBlockDim(sf::Vector2i);

struct AutomaticRerunSystem;

struct Block {
public:
  Block(AutomaticRerunSystem*);
  ~Block();

  void step();

  void kill(sf::Vector2i pos, DeathCause cause);

  [[nodiscard]] bool verifyGridIntegrity() const;
  
  [[nodiscard]] CellCluster &getCluster(sf::Vector2i pos);
  [[nodiscard]] const CellCluster &getCluster(sf::Vector2i pos) const;

#ifdef COLLECT_STATS
  Statistics stats;
#endif

private:
  static constexpr size_t CLUSTER_COUNT = sc::BLOCK_CELL_COUNT / 32;
  static constexpr uint32_t CLUSTER_COLS = uint32_t(sc::BLOCK_DIM.x / 32);
  static constexpr uint32_t CLUSTER_ROWS = uint32_t(sc::BLOCK_DIM.y);
  static constexpr uint32_t PROCESS_SEGMENT_HEIGHT = sc::BLOCK_DIM.y / 256;
  static constexpr uint32_t PROCESS_SEGMENT_COUNT = CLUSTER_ROWS / PROCESS_SEGMENT_HEIGHT;
  static constexpr uint64_t PHASES_PER_TICK = 3; // odd/even coloums, metabolize
  static constexpr uint64_t PHASE_STOP = ~uint64_t(0);

  std::array<CellCluster, CLUSTER_COUNT> cells;
  std::ranlux48 randomState;
  AutomaticRerunSystem* autoRerunSys;
  std::array<GenomeSlot, sc::BLOCK_CELL_COUNT> cellGenomeSlots;
  std::vector<std::unique_ptr<GenomePage>> genomePages;
  std::atomic<uint32_t> genomeCount{0};
  std::mutex genomeMutex;

  uint64_t tickCounter = 0;
  // empty clusters are excluded from all per-tick work; soil energy is evolved lazily via
  // evolveSoilToTick, stamped per cluster with the last tick the evolution was applied
  std::array<std::atomic<uint8_t>, CLUSTER_COUNT> clusterActive;
  std::array<uint32_t, CLUSTER_COUNT> clusterSoilTick;

  unsigned threadCount = 1;
  std::vector<std::thread> workers;
  // sprout deaths defer the energy redirect to the end of the tick, because
  // redirectEnergyToParent walks through arbitrary clusters and cannot run concurrently
  // with cluster updates
  std::vector<std::vector<std::pair<sf::Vector2i, char>>> redirectQueues;
#ifdef COLLECT_STATS
  void sampleOrganismSizes();
  std::vector<uint32_t> organismVisitStamp;
  std::vector<uint32_t> organismStack;
  uint32_t organismSampleGeneration = 0;
#endif
  uint64_t nextPhase = 1;
  std::atomic<uint64_t> phaseTicket{0};
  std::atomic<uint32_t> workCursor{0};
  std::atomic<uint32_t> barrierArrived{0};
  std::atomic<uint64_t> barrierGeneration{0};

  void update32Cells(sf::Vector2i first);

  void do32CellEnergyTransfers(sf::Vector2i first, __m256i updateMask);

  void updateSprout(sf::Vector2i pos);
  void updateSeed(sf::Vector2i pos);
  void prefetchSproutGenome(sf::Vector2i pos);

  // appends a genome and returns its index; safe to call from update threads,
  // readers can access existing genomes without locking
  uint32_t addGenome(Genome &&g);
  [[nodiscard]] Genome &genome(uint32_t idx) {
    return (*genomePages[idx >> GENOMES_PER_PAGE_BITS]).genomes[idx & (GENOMES_PER_PAGE - 1)];
  }

  void update32Leafs(sf::Vector2i first, __m256i leafMask);
  void update32Roots(sf::Vector2i first, __m256i rootMask);
  void update32Antennas(sf::Vector2i first, __m256i antennaMask);
  
  void redirectEnergyToParent(sf::Vector2i pos, char parent);
  void drainRedirects();

  void metabolizeCluster(size_t clusterIdx);
  void reactivateCluster(size_t clusterIdx);
  void evolveSoilToTick(size_t clusterIdx);
  void activateCellTarget(sf::Vector2i pos);
  void executePhase(uint64_t phase);
  void prefetchClusterData(size_t clusterIdx);
  void runPhase(uint64_t phase);
  void barrierWait();
  void workerLoop();
};
