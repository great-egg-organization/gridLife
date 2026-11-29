#pragma once

#include "simConstants.h"
#include <array>
#include <atomic>
#include <immintrin.h>
#include <random>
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
  std::atomic_uint ownerCount = 1;
  std::array<Gen, sc::GENOME_SIZE> genes;
  
  Genome() = default;
  Genome(Genome&);
  Genome& operator=(Genome&);
  Genome(Genome&&);
  Genome& operator=(Genome&&);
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

bool mutateGenome(Gen* first, Gen* last, std::ranlux48 &);
sf::Vector2i wrapToBlockDim(sf::Vector2i);

struct AutomaticRerunSystem;

struct Block {
public:
  Block(AutomaticRerunSystem*);

  void step();

  void kill(sf::Vector2i pos, DeathCause cause);

  [[nodiscard]] bool verifyGridIntegrity() const;
  
  [[nodiscard]] CellCluster &getCluster(sf::Vector2i pos);
  [[nodiscard]] const CellCluster &getCluster(sf::Vector2i pos) const;

#ifdef COLLECT_STATS
  Statistics stats;
#endif

private:
  std::array<CellCluster, sc::BLOCK_CELL_COUNT / 32> cells;
  std::ranlux48 randomState;
  AutomaticRerunSystem* autoRerunSys;
  std::array<uint, sc::BLOCK_CELL_COUNT> cellNextGenGrid;
  std::array<uint, sc::BLOCK_CELL_COUNT> cellGenomeIdxGrid;
  std::vector<Genome> genomes;

  void update32Cells(sf::Vector2i first);

  void do32CellEnergyTransfers(sf::Vector2i first, __m256i updateMask);

  void updateSprout(sf::Vector2i pos);
  void update32Leafs(sf::Vector2i first, __m256i leafMask);
  void update32Roots(sf::Vector2i first, __m256i rootMask);
  void update32Antennas(sf::Vector2i first, __m256i antennaMask);
  
  void redirectEnergyToParent(sf::Vector2i pos, char parent);
};
