#pragma once
#include <cstddef>
#include <cstdint>
#include "sfmlProxyTypes.h"

namespace sc{
	// mutations are done by recursively subdividing the genome with probability p=NUMERATOR/2^DENOMINATOR_LENGTH to continue at each step
	// the real probability of mutating any specific genome should then be p^log2(GENOME_SIZE) (However it isn't because determining semantic properties of programs is hard)
	constexpr int MUTATION_RATE_PER_LEVEL_NUMERATOR = 1;
	constexpr int MUTATION_RATE_PER_LEVEL_DENOMINATOR_LENGTH = 3;
	
	constexpr size_t GENOME_SIZE = 1 << 5; // must be a power of 2
	constexpr float CELL_TICK_ENERGY_CONSUMPTION = 4.0f;
	constexpr float CELL_TICK_ENERGY_DECAY_FACTOR = 0.999f;
	constexpr float LEAF_TICK_BASE_ENERGY_GEN = 12.5f; // interpolation based on organic matter, max at lethal
	constexpr float LEAF_TICK_MAX_ENERGY_GEN = 28.0f;
	constexpr float ROOT_SOIL_TICK_DEPLETION_FRACTION = 0.05f;
	constexpr float ROOT_EFFICIENCY = 1.2f;
	constexpr float ANTENNA_SOIL_TICK_DEPLETION_FRACTION = 0.05f;
	constexpr float ANTENNA_EFFICIENCY = 1.2f;
	constexpr float SPROUT_ENERGY_EXPENDITURE_FRACTION = 0.1f; // fraction of the sprout's available energy consumed to execute its genome
	constexpr float SEED_EJECT_COST = 100.0f; // energy an ejected seed carries with it, paid by the ejecting sprout
	constexpr float ENERGY_EXPENDED_PER_LIFETIME[7] = {0, 3.0f, 1.0f, 1.0f, 8.0f, 8.0f, 2.0f}; // NONE, LEAF, BRANCH, SPROUT, ROOT, ANTENNA, SEED
	constexpr float CELL_CREATE_COSTS[7] = {0, 500, 80, 80, 500, 300, 100}; // NONE, LEAF, BRANCH, SPROUT, ROOT, ANTENNA, SEED
	constexpr float CELL_INITIAL_ENERGY = 10;
	constexpr uint32_t MAX_CELL_LIFETIME = UINT32_MAX; // lifetime of cells that never die of old age (branches and sprouts)
	constexpr uint32_t MIN_INITIAL_LIFETIME = 100;
	constexpr float CELL_ENERGY_TRANSFER_BUFFER = 5.0f; // energy a cell keeps for itself when transferring energy to neighbors
	constexpr float LETHAL_ORGANIC_MATTER = 1200;
	constexpr float NORMAL_SOIL_ENERGY_LEVEL = 800;
	constexpr float LETHAL_SOIL_ENERGY = 1200;
	constexpr float CELL_DEATH_BASE_ENERGY = 60;
	constexpr float CELL_DEATH_ORGANIC_MATTER = 60;
	constexpr float CELL_DEATH_ENERGY_INTO_SOIL_ENERGY_FRACTION = 0.9f;
	constexpr float CELL_DEATH_ENERGY_INTO_ORGANIC_MATTER_FRACTION = 0.01f;
	constexpr float SOIL_ENERGY_TICK_CHANGE_AMOUNT = 1.0f;
	constexpr float SOIL_ENERGY_TICK_DECAY_FACTOR = 0.99f;
	
	constexpr size_t GENOME_STIMULUS_RESPONSE_COUNT = 4; // stimulus-response pairs per gene
	constexpr float STIMULUS_MAX_SELF_ENERGY = 10000.0f; // upper bound of self energy stimulus ranges

	enum Direction : char {
		ABOVEBIT = 1,
		BELOWBIT = 2,
		LEFTBIT = 4,
		RIGHTBIT = 8,
	};
	
	constexpr char UPDATED_FLAG = 127;
	
	constexpr uint32_t STATS_SAMPLE_INTERVAL = 16;
	
	constexpr sf::Vector2i BLOCK_DIM = sf::Vector2i{4096, 4096};
	constexpr size_t BLOCK_CELL_COUNT = BLOCK_DIM.x*BLOCK_DIM.y;
}
