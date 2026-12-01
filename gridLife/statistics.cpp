#ifdef COLLECT_STATS

#include "statistics.h"
#include "simConstants.h"
#include <cassert>
#include <sstream>

static std::string cellTypeToString(CellType t){
	switch (t){
    case NONE: return "NONE";
    case LEAF: return "LEAF";
    case BRANCH: return "BRANCH";
    case SPROUT: return "SPROUT";
    case ROOT: return "ROOT";
    case ANTENNA: return "ANTENNA";
    case SEED: return "SEED";
    default: assert(false);
  }
  return "";
}

static std::string deathCauseToString(DeathCause d){
	switch (d){
		case OLD_AGE: return "OLD_AGE";
		case LETHAL_ORGANIC_MATTER: return "LETHAL_ORGANIC_MATTER";
		case LETHAL_SOIL_ENERGY: return "LETHAL_SOIL_ENERGY";
		case NO_ENERGY: return "NO_ENERGY";
		case NO_ENERGY_DIRECTION: return "NO_ENERGY_DIRECTION";
		case OVERGROWN: return "OVERGROWN";
		default: assert(false);
	}
	return "";
}

static std::string logHistogramToString(const LogHistogram &h){
	std::stringstream result;
	result << "  samples: " << h.count << ", sum: " << h.sum << ", average: " << (h.count ? (double)h.sum / h.count : 0.0) << ", max: " << h.max << "\n";
	for (unsigned b = 0; b < STATS_HISTOGRAM_BUCKETS; ++b){
		if (h.buckets[b]){
			uint64_t lower = 1ull << b;
			uint64_t upper = (b + 1 < STATS_HISTOGRAM_BUCKETS) ? ((1ull << (b + 1)) - 1) : ~uint64_t(0);
			result << "  [" << lower << ", " << upper << "]: " << h.buckets[b] << "\n";
		}
	}
	return result.str();
}

Statistics::operator std::string(){
	std::stringstream result;
	result << "energy generated:\n";
	for (CellType t=LEAF; t < CELL_TYPE_COUNT; t = (CellType)((unsigned char)t + 1)){
		result << "  " << cellTypeToString(t) << ": " << energyGenerated[t] << "\n";
	}
	result << "\nenergy consumed:\n";
	for (CellType t=LEAF; t < CELL_TYPE_COUNT; t = (CellType)((unsigned char)t + 1)){
		result << "  " << cellTypeToString(t) << ": " << energyConsumed[t] << "\n";
	}
	result << "\ndeaths:\n";
	for (CellType t=LEAF; t < CELL_TYPE_COUNT; t = (CellType)((unsigned char)t + 1)){
		uint64_t sum = 0;
		for (DeathCause d=OLD_AGE; d < DEATH_CAUSE_COUNT; d=(DeathCause)((unsigned char)d + 1)){
			sum += deaths[d][t];
		}
		result << "  " << cellTypeToString(t) << "(total " << sum << "):\n";
		for (DeathCause d=OLD_AGE; d < DEATH_CAUSE_COUNT; d=(DeathCause)((unsigned char)d + 1)){
			result << "    " << deathCauseToString(d) << ": " << deaths[d][t] << "\n";
		}
	}
	
	result << "\ncells produced:\n";
	for (CellType t=LEAF; t < CELL_TYPE_COUNT; t = (CellType)((unsigned char)t + 1)){
		result << "  " << cellTypeToString(t) << ": " << cellsProduced[t] << "\n";
	}
	
	result << "\norganism sizes (sampled every " << sc::STATS_SAMPLE_INTERVAL << " ticks):\n";
	result << logHistogramToString(organismSizes);
	
	result << "\nredirectEnergyToParent chain lengths:\n";
	result << logHistogramToString(redirectChainLengths);
	
	return result.str();
}

#endif