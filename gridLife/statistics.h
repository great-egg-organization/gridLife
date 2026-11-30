#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <string>

enum CellType : unsigned char { NONE, LEAF, BRANCH, SPROUT, ROOT, ANTENNA, SEED, CELL_TYPE_COUNT };

enum DeathCause : unsigned char {
  OLD_AGE,
  LETHAL_ORGANIC_MATTER,
  LETHAL_SOIL_ENERGY,
  NO_ENERGY,
  NO_ENERGY_DIRECTION,
  OVERGROWN,
  DEATH_CAUSE_COUNT
};

enum EnergyConsumptionCause : unsigned char {
  METABOLISM,
  SPROUT_GENOME_EXECUTION,
  CELL_CREATION,
  ENERGY_CONSUMPTION_CAUSE_COUNT
};

constexpr unsigned STATS_HISTOGRAM_BUCKETS = 25;

// bucket i counts values in [2^i, 2^(i+1))
struct LogHistogram {
  std::array<uint64_t, STATS_HISTOGRAM_BUCKETS> buckets{};
  uint64_t count = 0;
  uint64_t sum = 0;
  uint64_t max = 0;
  
  void record(uint64_t value) {
    unsigned bucket = value ? (unsigned)std::min<uint64_t>(std::bit_width(value) - 1, STATS_HISTOGRAM_BUCKETS - 1) : 0;
    ++buckets[bucket];
    ++count;
    sum += value;
    max = std::max(max, value);
  }
};

struct Statistics {
  std::array<float, CELL_TYPE_COUNT> energyGenerated{};
  std::array<float, ENERGY_CONSUMPTION_CAUSE_COUNT> energyConsumed{};
  std::array<std::array<uint64_t, CELL_TYPE_COUNT>, DEATH_CAUSE_COUNT> deaths{};
  std::array<uint64_t, CELL_TYPE_COUNT> cellsProduced{};
  LogHistogram organismSizes;
  LogHistogram redirectChainLengths;
  
  operator std::string();
};
