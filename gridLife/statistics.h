#pragma once

#include <array>
#include <cstdint>
#include <string>

enum CellType : unsigned char { NONE, LEAF, BRANCH, SPROUT, ROOT, ANTENNA, CELL_TYPE_COUNT };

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

struct Statistics {
  std::array<float, CELL_TYPE_COUNT> energyGenerated{};
  std::array<float, ENERGY_CONSUMPTION_CAUSE_COUNT> energyConsumed{};
  std::array<std::array<uint64_t, CELL_TYPE_COUNT>, DEATH_CAUSE_COUNT> deaths{};
  std::array<uint64_t, CELL_TYPE_COUNT> cellsProduced{};
  
  operator std::string();
};
