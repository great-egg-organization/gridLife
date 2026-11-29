#ifdef COLLECT_STATS

#include "statistics.h"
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
	
	return result.str();
}

#endif