#include "block.h"
#include "simConstants.h"
#include "automaticRerunSystem.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <immintrin.h>
#include <math.h>
#include <memory.h>
#include <random>
#include <stack>
#include <fstream>
#include <cstdlib>
#include <sys/mman.h>

static unsigned effectiveThreadCount() {
  unsigned hw = std::max(1u, std::thread::hardware_concurrency());
  {
    std::ifstream v2("/sys/fs/cgroup/cpu.max");
    std::string quotaStr;
    if (v2 >> quotaStr) {
      if (quotaStr != "max") {
        long period = 100000;
        v2 >> period;
        long quota = std::atol(quotaStr.c_str());
        if (quota > 0 && period > 0) {
          return std::max(1u, unsigned((quota + period - 1) / period));
        }
      }
      return hw;
    }
  }
  {
    std::ifstream quotaFile("/sys/fs/cgroup/cpu/cpu.cfs_quota_us");
    std::ifstream periodFile("/sys/fs/cgroup/cpu/cpu.cfs_period_us");
    long quota = 0;
    long period = 0;
    if ((quotaFile >> quota) && (periodFile >> period) && quota > 0 && period > 0) {
      return std::max(1u, unsigned((quota + period - 1) / period));
    }
  }
  return hw;
}

// Assuming 'src_256' contains 32 unsigned 8-bit integers
static void expand_32_bytes_unsigned(__m256i src_256, __m256i &out0, __m256i &out1, __m256i &out2, __m256i &out3) {

  __m128i low_128 = _mm256_castsi256_si128(src_256);
  __m128i high_128 = _mm256_extracti128_si256(src_256, 1);

  // Lower Lane Conversions
  out0 = _mm256_cvtepu8_epi32(low_128);
  out1 = _mm256_cvtepu8_epi32(_mm_srli_si128(low_128, 8));

  // Upper Lane Conversions
  out2 = _mm256_cvtepu8_epi32(high_128);
  out3 = _mm256_cvtepu8_epi32(_mm_srli_si128(high_128, 8));
}

// Assuming 'src_256' contains 32 signed 8-bit integers
static void expand_32_bytes_signed(__m256i src_256, __m256i &out0,
                                   __m256i &out1, __m256i &out2,
                                   __m256i &out3) {

  __m128i low_128 = _mm256_castsi256_si128(src_256);
  __m128i high_128 = _mm256_extracti128_si256(src_256, 1);

  // Lower Lane Conversions
  out0 = _mm256_cvtepi8_epi32(low_128);
  out1 = _mm256_cvtepi8_epi32(_mm_srli_si128(low_128, 8));

  // Upper Lane Conversions
  out2 = _mm256_cvtepi8_epi32(high_128);
  out3 = _mm256_cvtepi8_epi32(_mm_srli_si128(high_128, 8));
}

static void randomizeGene(Gen &gene, std::ranlux48 &engine) {
  constexpr std::array possibilities = { NONE, LEAF, SPROUT, ROOT, ANTENNA, SEED };
  constexpr std::array growDirs = { GrowDirection::FORWARD, GrowDirection::LEFT, GrowDirection::RIGHT };
  std::uniform_int_distribution<int> cellTypeDist(0, possibilities.size() - 1);
  std::uniform_int_distribution<int> jumpDist(0, sc::GENOME_SIZE-1);
  std::uniform_int_distribution<int> growDirDist(0, growDirs.size() - 1);

  auto randomRange = [&engine](float bound) {
    float center = std::uniform_real_distribution<float>(0, bound)(engine);
    float width = std::uniform_real_distribution<float>(0, bound / 2)(engine);
    return std::pair<float, float>{std::max(0.0f, center - width), std::min(bound, center + width)};
  };

  gene.left = possibilities[cellTypeDist(engine)];
  gene.right = possibilities[cellTypeDist(engine)];
  gene.nextGenSuccess = jumpDist(engine);
  gene.nextGenFail = jumpDist(engine);
  gene.growDirection = growDirs[growDirDist(engine)];
  for (StimulusResponse &sr : gene.stimulusResponses) {
    auto soil = randomRange(sc::LETHAL_SOIL_ENERGY);
    auto organic = randomRange(sc::LETHAL_ORGANIC_MATTER);
    auto self = randomRange(sc::STIMULUS_MAX_SELF_ENERGY);
    sr.soilEnergyMin = soil.first;
    sr.soilEnergyMax = soil.second;
    sr.organicMatterMin = organic.first;
    sr.organicMatterMax = organic.second;
    sr.selfEnergyMin = self.first;
    sr.selfEnergyMax = self.second;
    sr.response = jumpDist(engine);
  }
}

// walks the mutation recursion once; randomizes only the genes that get mutated and records
// them so the caller only has to copy the parent genome when a mutation actually happened
static bool computeMutations(std::ranlux48 &engine, std::pair<int, Gen> *out, size_t &outSize) {
  constexpr int MASK = (1 << sc::MUTATION_RATE_PER_LEVEL_DENOMINATOR_LENGTH) - 1;
  
  bool anyMutation = false;
  outSize = 0;
  int bitsLeft = 0;
  size_t randomBitstring = 0;
  ptrdiff_t currentJumpDist = sc::GENOME_SIZE;
  ptrdiff_t currentLeftBound = 0;
  std::stack<char> pseudoCallstack;
  pseudoCallstack.push(false);
  while (currentLeftBound < (ptrdiff_t)sc::GENOME_SIZE){
    if (currentJumpDist == 1){
      randomizeGene(out[outSize].second, engine);
      out[outSize].first = (int)currentLeftBound;
      ++outSize;
      anyMutation = true;
      ++currentLeftBound;
      
      while (pseudoCallstack.top()){
		    currentJumpDist *= 2;
		    pseudoCallstack.pop();
		  }
		  if (pseudoCallstack.empty()){
		    assert(currentLeftBound == (ptrdiff_t)sc::GENOME_SIZE);
		    break;
		  }
		  pseudoCallstack.pop();
		  pseudoCallstack.push(true);
		  
      continue;
    }
    
    bitsLeft -= sc::MUTATION_RATE_PER_LEVEL_DENOMINATOR_LENGTH;
    randomBitstring = randomBitstring >> sc::MUTATION_RATE_PER_LEVEL_DENOMINATOR_LENGTH;
    if (bitsLeft < sc::MUTATION_RATE_PER_LEVEL_DENOMINATOR_LENGTH){
      randomBitstring = engine();
      bitsLeft = 48;
    }
    
		if ((randomBitstring & MASK) < sc::MUTATION_RATE_PER_LEVEL_NUMERATOR){
		  currentJumpDist /= 2;
		  pseudoCallstack.push(false);
		}
		else {
		  currentLeftBound += currentJumpDist;
		  while (pseudoCallstack.top()){
		    currentJumpDist *= 2;
		    pseudoCallstack.pop();
		  }
		  if (pseudoCallstack.empty()){
		    assert(currentLeftBound == (ptrdiff_t)sc::GENOME_SIZE);
		    break;
		  }
		  pseudoCallstack.pop();
		  pseudoCallstack.push(true);
		}
  }
  
  return anyMutation;
}

sf::Vector2i wrapToBlockDim(sf::Vector2i vec){
  if constexpr ((sc::BLOCK_DIM.x & (sc::BLOCK_DIM.x - 1)) == 0) {
    vec.x &= sc::BLOCK_DIM.x - 1;
  } else {
    vec.x += sc::BLOCK_DIM.x;
    vec.x %= sc::BLOCK_DIM.x;
  }
  if constexpr ((sc::BLOCK_DIM.y & (sc::BLOCK_DIM.y - 1)) == 0) {
    vec.y &= sc::BLOCK_DIM.y - 1;
  } else {
    vec.y += sc::BLOCK_DIM.y;
    vec.y %= sc::BLOCK_DIM.y;
  }
  
  return vec;
}

#ifdef NDEBUG
static std::atomic<unsigned> rngSeedCounter{1};
#endif

static thread_local uint32_t threadLocalWorkerIndex = 0;
#ifdef NDEBUG
static std::ranlux48 &threadRng() {
  static thread_local std::ranlux48 rng{rngSeedCounter.fetch_add(1)};
  return rng;
}
#else
[[maybe_unused]] static std::ranlux48 &threadRng() {
  static thread_local std::ranlux48 rng{1};
  return rng;
}
#endif

uint32_t Block::addGenome(Genome &&g) {
  std::lock_guard<std::mutex> lock(genomeMutex);
  uint32_t idx = genomeCount.load(std::memory_order_relaxed);
  if ((idx & (GENOMES_PER_PAGE - 1)) == 0) {
    auto page = std::make_unique<GenomePage>();
    void *pagePtr = page.get();
    uintptr_t addr = reinterpret_cast<uintptr_t>(pagePtr);
    uintptr_t aligned = (addr + 4095) & ~uintptr_t(4095);
    madvise((void *)aligned, sizeof(GenomePage) - (aligned - addr), MADV_HUGEPAGE);
    genomePages[idx >> GENOMES_PER_PAGE_BITS] = std::move(page);
  }
  (*genomePages[idx >> GENOMES_PER_PAGE_BITS]).genomes[idx & (GENOMES_PER_PAGE - 1)] = std::move(g);
  genomeCount.store(idx + 1, std::memory_order_release);
  return idx;
}

Block::Block(AutomaticRerunSystem* rerunSys) : randomState(4), autoRerunSys(rerunSys), redirectQueues() {
  static_assert((sc::BLOCK_DIM.y / (2*PROCESS_SEGMENT_COUNT) * 2 * PROCESS_SEGMENT_COUNT) == sc::BLOCK_DIM.y);
  
  {
    uintptr_t addr = reinterpret_cast<uintptr_t>(this);
    uintptr_t aligned = (addr + 4095) & ~uintptr_t(4095);
    madvise((void *)aligned, sizeof(Block) - (aligned - addr), MADV_HUGEPAGE);
  }
  memset(cells.data(), 0, cells.size() * sizeof(cells[0]));
  memset(cellGenomeSlots.data(), 0, cellGenomeSlots.size() * sizeof(cellGenomeSlots[0]));
  memset(clusterSoilTick.data(), 0, clusterSoilTick.size());
  
  for (size_t i = 0; i < CLUSTER_COUNT; ++i) {
    clusterActive[i].store(0, std::memory_order_relaxed);
  }
  
  // page pointers are only ever written before genomeCount makes them reachable,
  // so sizing the full pointer array up front keeps readers lock-free
  genomePages.resize((0xFFFFFFFFu >> GENOMES_PER_PAGE_BITS) + 1);
  for (int x=8; x < sc::BLOCK_DIM.x; x+=16){
    for (int y=8; y < sc::BLOCK_DIM.y; y+=16){
      Genome initialGenome;
  		for (int i=0; i < sc::GENOME_SIZE; ++i){
      		randomizeGene(initialGenome.genes[i], randomState);
  		}
      uint32_t genomeIdx = addGenome(std::move(initialGenome));
     
      sf::Vector2i pos{x,y};
      cellGenomeSlots[x + sc::BLOCK_DIM.x*y] = {genomeIdx, 0u};
      CellCluster& cluster = getCluster(pos);
  		cluster.lType[pos.x%32] = SPROUT;
  		cluster.lEnergy[pos.x%32] = 10000.0f;
  		cluster.lnewEnergy[pos.x%32] = 10000.0f;
  		cluster.lTimeToLive[pos.x%32] = sc::MAX_CELL_LIFETIME;
      clusterActive[(pos.x + pos.y * sc::BLOCK_DIM.x) / 32].store(1, std::memory_order_relaxed);
    }
  }
  
  for (int x=0; x < sc::BLOCK_DIM.x; x += 32){
    for (int y=0; y < sc::BLOCK_DIM.y; ++y){
      CellCluster& cluster = getCluster({x,y});
      for (int i=0; i < 32; ++i){
        int distX = x + i - sc::BLOCK_DIM.x/2;
        int distY = y - sc::BLOCK_DIM.y/2;
        float dist = std::sqrtf(distX*distX + distY*distY);
        cluster.lSoilOrganicMatter[i] = std::max(sc::LETHAL_SOIL_ENERGY - 4*dist, 100.0f);
      }
    }
  }

#ifdef NDEBUG
  threadCount = effectiveThreadCount();
#else
  threadCount = 1; // keep ADD_CHECK rerun semantics deterministic
#endif
  redirectQueues.resize(threadCount);
  for (unsigned t = 1; t < threadCount; ++t) {
    workers.emplace_back([this, t]{ threadLocalWorkerIndex = t; workerLoop(); });
  }
}

void Block::drainRedirects() {
  for (auto &queue : redirectQueues) {
    for (const auto &request : queue) {
      redirectEnergyToParent(request.first, request.second);
    }
    queue.clear();
  }
}

Block::~Block() {
  if (!workers.empty()) {
    phaseTicket.store(PHASE_STOP, std::memory_order_release);
    for (std::thread &worker : workers) {
      worker.join();
    }
  }
}

#ifdef NDEBUG
#define ADD_CHECK(x) (void)0
#else
#define ADD_CHECK(x) autoRerunSys->addCheck(x)
#endif

static inline __m256 approachAVX2(__m256 s, __m256 m, __m256 t, __m256 x) {
  // max(min(tx+s,m),tx-s)
	
	__m256 xMult = _mm256_mul_ps(x, t);
  __m256 txPlusS = _mm256_add_ps(xMult, s);
  __m256 txMinS = _mm256_sub_ps(xMult, s);
  __m256 min = _mm256_min_ps(txPlusS, m);
  return _mm256_max_ps(min, txMinS);
}

#ifdef COLLECT_STATS
static inline float hsum256_ps(__m256 v) {
  __m128 lo = _mm256_castps256_ps128(v);
  __m128 hi = _mm256_extractf128_ps(v, 1);
  __m128 sum4 = _mm_add_ps(lo, hi);
  __m128 sum2 = _mm_add_ps(sum4, _mm_movehl_ps(sum4, sum4));
  __m128 sum1 = _mm_add_ss(sum2, _mm_shuffle_ps(sum2, sum2, 1));
  return _mm_cvtss_f32(sum1);
}
#endif

// soil energy is only evolved lazily when a cluster's soil is accessed:
// per tick the recursion is soilEnergy = max(min(0.99*soilEnergy + 1, NORMAL_SOIL_ENERGY_LEVEL), 0.99*soilEnergy - 1)
// which is soilEnergy = 100 + (soilEnergy - 100)*0.99^dt as long as soilEnergy <= 808,
// and max(800, 0.99*soilEnergy - 1) per tick above that
void Block::evolveSoilToTick(size_t clusterIdx) {
  uint32_t now = (uint32_t)tickCounter;
  uint32_t last = clusterSoilTick[clusterIdx];
  if (last == now) {
    return;
  }
  clusterSoilTick[clusterIdx] = now;
  uint32_t dt = now - last;
  CellCluster &cluster = cells[clusterIdx];
  __m256 decay = _mm256_set1_ps(dt == 1 ? 0.99f : std::pow(0.99f, (float)dt));
  __m256 equilibrium = _mm256_set1_ps(100.0f);
  __m256 highThreshold = _mm256_set1_ps(808.0f);
  for (int j = 0; j < 4; ++j) {
    __m256 s = cluster.soilEnergy[j];
    __m256 fast = _mm256_fmadd_ps(_mm256_sub_ps(s, equilibrium), decay, equilibrium);
    uint32_t high = (uint32_t)_mm256_movemask_ps(_mm256_cmp_ps(s, highThreshold, _CMP_GT_OQ));
    if (high) {
      // lanes pushed above the equilibrium band (e.g. by deaths) decay by at most one unit per tick
      float src[8];
      float result[8];
      _mm256_storeu_ps(src, s);
      _mm256_storeu_ps(result, fast);
      while (high) {
        int lane = __builtin_ctz(high);
        high &= high - 1;
        float v = src[lane];
        uint32_t d = dt;
        while (d && v > 808.0f) {
          v = std::max(800.0f, 0.99f*v - 1.0f);
          --d;
        }
        result[lane] = d ? 100.0f + (v - 100.0f) * std::pow(0.99f, (float)d) : v;
      }
      cluster.soilEnergy[j] = _mm256_loadu_ps(result);
    } else {
      cluster.soilEnergy[j] = fast;
    }
  }
}

void Block::metabolizeCluster(size_t clusterIdx) {
  CellCluster &cluster = cells[clusterIdx];
  
  {
  	__m256 s = _mm256_set1_ps(sc::CELL_TICK_ENERGY_CONSUMPTION);
  	__m256 m = _mm256_setzero_ps();
  	__m256 t = _mm256_set1_ps(sc::CELL_TICK_ENERGY_DECAY_FACTOR);

#ifdef COLLECT_STATS
  	for (int j = 0; j < 4; ++j) {
  	  stats.energyConsumed[METABOLISM] += hsum256_ps(cluster.newEnergy[j]);
  	}
#endif
  // commit of the previous tick's transfers (newEnergy) fused with the metabolism update
  	for (int j = 0; j < 4; ++j) {
  	  __m256 e = approachAVX2(s, m, t, cluster.newEnergy[j]);
  	  cluster.energy[j] = e;
  	  cluster.newEnergy[j] = e;
  	}

#ifdef COLLECT_STATS
  	for (int j = 0; j < 4; ++j) {
  	  stats.energyConsumed[METABOLISM] -= hsum256_ps(cluster.energy[j]);
  	}
#endif
  }

  cluster.updated = _mm256_setzero_si256();

  if (_mm256_movemask_epi8(_mm256_cmpeq_epi8(cluster.type, _mm256_setzero_si256())) == -1) {
    clusterActive[clusterIdx].store(0, std::memory_order_relaxed);
  }
}

void Block::reactivateCluster(size_t clusterIdx) {
  evolveSoilToTick(clusterIdx);
}

void Block::activateCellTarget(sf::Vector2i pos) {
  pos = wrapToBlockDim(pos);
  size_t clusterIdx = (pos.x + pos.y * sc::BLOCK_DIM.x) / 32;
  uint8_t expected = 0;
  if (clusterActive[clusterIdx].compare_exchange_strong(expected, 1, std::memory_order_relaxed)) {
    reactivateCluster(clusterIdx);
  }
}

void Block::prefetchClusterData(size_t clusterIdx) {
  const char *base = (const char *)&cells[clusterIdx];
  for (size_t line = 0; line < sizeof(CellCluster); line += 64) {
    _mm_prefetch(base + line, _MM_HINT_T0);
  }
}

void Block::executePhase(uint64_t phase) {
  unsigned kind = unsigned((phase - 1) % PHASES_PER_TICK);

  // scans clusterActive in 32-flag groups with SIMD, appending active cluster indices to out
  auto scanActive = [this](uint32_t base, uint32_t end, uint32_t *out, uint32_t outCount) {
    const uint8_t *active = reinterpret_cast<const uint8_t *>(clusterActive.data());
    const __m256i zero = _mm256_setzero_si256();
    for (uint32_t i = base; i < end; i += 32) {
      uint32_t mask = (uint32_t)_mm256_movemask_epi8(_mm256_cmpgt_epi8(_mm256_loadu_si256((const __m256i *)(active + i)), zero));
      while (mask) {
        out[outCount++] = i + __builtin_ctz(mask);
        mask &= mask - 1;
      }
    }
    return outCount;
  };

  if (kind == 0) {
    constexpr uint32_t CHUNK = 256;
    uint32_t activeList[CHUNK];
    for (;;) {
      uint32_t start = workCursor.fetch_add(CHUNK, std::memory_order_relaxed);
      if (start >= CLUSTER_COUNT) {
        break;
      }
      uint32_t end = std::min<uint32_t>(start + CHUNK, CLUSTER_COUNT);
      uint32_t nActive = scanActive(start, end, activeList, 0);
      for (uint32_t i = 0; i < nActive; ++i) {
        if (i + 2 < nActive) {
          prefetchClusterData(activeList[i + 2]);
        }
        metabolizeCluster(activeList[i]);
      }
    }
    return;
  }

  for (;;) {
    uint32_t k = workCursor.fetch_add(1, std::memory_order_relaxed);
    if (k >= PROCESS_SEGMENT_COUNT/2) {
      break;
    }
    uint32_t pyFirstCluster = (kind-1+2*k)*PROCESS_SEGMENT_HEIGHT;
    uint32_t pyLastCluster = pyFirstCluster + PROCESS_SEGMENT_HEIGHT;
    uint32_t firstClusterIndex = pyFirstCluster*CLUSTER_COLS;
    uint32_t lastClusterIndex = pyLastCluster*CLUSTER_COLS;
    uint32_t activeList[PROCESS_SEGMENT_HEIGHT*CLUSTER_COLS];
    uint32_t nActive = scanActive(firstClusterIndex, lastClusterIndex, activeList, 0);
    for (uint32_t i = 0; i < nActive; ++i) {
      if (i + 2 < nActive) {
        prefetchClusterData(activeList[i + 2]);
      }
      size_t clusterIdx = activeList[i];
      update32Cells(sf::Vector2i{int((clusterIdx % CLUSTER_COLS) * 32), int(clusterIdx / CLUSTER_COLS)});
    }
  }
}

void Block::barrierWait() {
  uint64_t generation = barrierGeneration.load(std::memory_order_acquire);
  if (barrierArrived.fetch_add(1, std::memory_order_acq_rel) + 1 == threadCount) {
    barrierArrived.store(0, std::memory_order_relaxed);
    barrierGeneration.store(generation + 1, std::memory_order_release);
  }
  else {
    while (barrierGeneration.load(std::memory_order_acquire) == generation) {
      _mm_pause();
    }
  }
}

void Block::runPhase(uint64_t phase) {
  workCursor.store(0, std::memory_order_relaxed);
  phaseTicket.store(phase, std::memory_order_release);
  executePhase(phase);
  if (!workers.empty()) {
    barrierWait();
  }
}

void Block::workerLoop() {
  uint64_t seen = 0;
  for (;;) {
    uint64_t phase = phaseTicket.load(std::memory_order_acquire);
    if (phase == seen) {
      _mm_pause();
      continue;
    }
    if (phase == PHASE_STOP) {
      return;
    }
    seen = phase;
    executePhase(phase);
    barrierWait();
  }
}

void Block::step() {
  ++tickCounter;
  
  runPhase(nextPhase++); // kind 0: fused commit of last tick's transfers + metabolism + soil
  
  ADD_CHECK([this](){return verifyGridIntegrity();});
  
  for (uint64_t c = 1; c < PHASES_PER_TICK; ++c) {
    runPhase(nextPhase++);
  }
  
  drainRedirects();
  
#ifdef COLLECT_STATS
  if (tickCounter % sc::STATS_SAMPLE_INTERVAL == 0) {
    sampleOrganismSizes();
  }
#endif
  
  ADD_CHECK(verifyGridIntegrity());
}

void Block::update32Cells(sf::Vector2i pos) {
  evolveSoilToTick(size_t(pos.x + pos.y * sc::BLOCK_DIM.x) / 32);
  CellCluster &cluster = getCluster(pos);

  __m256i toUpdate = _mm256_cmpgt_epi8(cluster.type, cluster.updated);

  if (_mm256_testz_si256(toUpdate, toUpdate)) {
    return;
  }

  int updateMask = _mm256_movemask_epi8(toUpdate);
  {
    __m256i preSproutMask = _mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SPROUT));
    if (!_mm256_testz_si256(preSproutMask, preSproutMask)) {
      size_t clusterIdx = size_t(pos.x + pos.y * sc::BLOCK_DIM.x) / 32;
      size_t above = clusterIdx + CLUSTER_COLS;
      size_t below = clusterIdx - CLUSTER_COLS;
      if (clusterIdx >= CLUSTER_COLS) {
        _mm_prefetch((const char *)&cells[below].type, _MM_HINT_T0);
      }
      if (above < CLUSTER_COUNT) {
        _mm_prefetch((const char *)&cells[above].type, _MM_HINT_T0);
      }
      if (clusterIdx % CLUSTER_COLS) {
        _mm_prefetch((const char *)&cells[clusterIdx - 1].type, _MM_HINT_T0);
      }
      if (clusterIdx % CLUSTER_COLS != CLUSTER_COLS - 1) {
        _mm_prefetch((const char *)&cells[clusterIdx + 1].type, _MM_HINT_T0);
      }
      const char *slotBase = (const char *)&cellGenomeSlots[clusterIdx * 32];
      for (size_t line = 0; line < 32 * sizeof(GenomeSlot); line += 64) {
        _mm_prefetch(slotBase + line, _MM_HINT_T0);
      }
    }
  }
  __m256i updateMasksLoop[4];
  expand_32_bytes_signed(toUpdate, updateMasksLoop[0], updateMasksLoop[1], updateMasksLoop[2], updateMasksLoop[3]);

  __m256i _BRANCH = _mm256_set1_epi8(BRANCH);
  int branchMask = _mm256_movemask_epi8(_mm256_cmpeq_epi8(cluster.type, _BRANCH));

  __m256i ZERO = _mm256_setzero_si256();
  __m256i ONE = _mm256_set1_epi32(1);

  for (int i = 0; i < 4; ++i) {
    cluster.timeToLive[i] = _mm256_sub_epi32(cluster.timeToLive[i], _mm256_blendv_epi8(ZERO, ONE, updateMasksLoop[i]));

    __m256i noMoreTimeToLive = _mm256_and_si256(_mm256_cmpeq_epi32(cluster.timeToLive[i], ZERO), updateMasksLoop[i]);
    int movedMaskTTL =_mm256_movemask_ps(_mm256_castsi256_ps(noMoreTimeToLive));

    __m256 deathByOrganicMatter = _mm256_and_ps(_mm256_cmp_ps(cluster.soilOrganicMatter[i],_mm256_set1_ps(sc::LETHAL_ORGANIC_MATTER), _CMP_GT_OQ),_mm256_castsi256_ps(updateMasksLoop[i]));
    int movedMaskOM = _mm256_movemask_ps(deathByOrganicMatter);

    __m256 deathBySoilEnergy = _mm256_and_ps(_mm256_cmp_ps(cluster.soilEnergy[i],_mm256_set1_ps(sc::LETHAL_SOIL_ENERGY), _CMP_GT_OQ),_mm256_castsi256_ps(updateMasksLoop[i]));
    int movedMaskSE = _mm256_movemask_ps(deathBySoilEnergy);

    __m256 deathByNoEnergy = _mm256_and_ps(_mm256_cmp_ps(cluster.energy[i],_mm256_setzero_ps(), _CMP_LE_OQ),_mm256_castsi256_ps(updateMasksLoop[i]));
    int movedMaskNoEnergy = _mm256_movemask_ps(deathByNoEnergy);

    int doomedMask = movedMaskTTL | movedMaskOM | movedMaskSE | movedMaskNoEnergy;

    while (doomedMask) {
      ADD_CHECK([&](){return verifyGridIntegrity();});
      int laneBit = __builtin_ctz(doomedMask);
      int lane = laneBit + 8 * i;
      DeathCause cause = (movedMaskTTL & (1u << laneBit)) ? OLD_AGE
                       : (movedMaskOM & (1u << laneBit)) ? LETHAL_ORGANIC_MATTER
                       : (movedMaskSE & (1u << laneBit)) ? LETHAL_SOIL_ENERGY
                       : NO_ENERGY;
      kill(pos + sf::Vector2i(lane, 0), cause);
      ADD_CHECK([&](){return verifyGridIntegrity();});
      doomedMask &= doomedMask - 1;
    }
  }
  
  toUpdate = _mm256_cmpgt_epi8(cluster.type, cluster.updated);
  __m256i sproutMask = _mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SPROUT));
  int movedUSM = _mm256_movemask_epi8(_mm256_and_si256(sproutMask, toUpdate));

  {
    uint32_t prefetchMask = (uint32_t)movedUSM;
    while (prefetchMask) {
      prefetchSproutGenome(pos + sf::Vector2i(__builtin_ctz(prefetchMask), 0));
      prefetchMask &= prefetchMask - 1;
    }
  }

  while (movedUSM) {
    sf::Vector2i _pos = pos + sf::Vector2i(__builtin_ctz(movedUSM), 0);

    updateSprout(_pos);
    ADD_CHECK([this](){return verifyGridIntegrity();});

    movedUSM &= movedUSM - 1;
    toUpdate = _mm256_cmpgt_epi8(cluster.type, cluster.updated);
		movedUSM &= _mm256_movemask_epi8(toUpdate);
  }
  
  __m256i seedMask = _mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SEED));
  int movedSeedMask = _mm256_movemask_epi8(_mm256_and_si256(seedMask, toUpdate));

  while (movedSeedMask) {
    sf::Vector2i _pos = pos + sf::Vector2i(__builtin_ctz(movedSeedMask), 0);

    updateSeed(_pos);
    ADD_CHECK([this](){return verifyGridIntegrity();});

    movedSeedMask &= movedSeedMask - 1;
    toUpdate = _mm256_cmpgt_epi8(cluster.type, cluster.updated);
		movedSeedMask &= _mm256_movemask_epi8(toUpdate);
		movedSeedMask &= _mm256_movemask_epi8(_mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SEED)));
  }
  
  __m256i leafMask = _mm256_and_si256(_mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(LEAF)), toUpdate);
  __m256i rootMask = _mm256_and_si256(_mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(ROOT)), toUpdate);
  __m256i antennaMask = _mm256_and_si256(_mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(ANTENNA)), toUpdate);

	if (!_mm256_testz_si256(leafMask, leafMask)){
  	update32Leafs(pos, leafMask);
  	ADD_CHECK([this](){return verifyGridIntegrity();});
	}
	if (!_mm256_testz_si256(rootMask, rootMask)){
	  update32Roots(pos, rootMask);
  	ADD_CHECK([this](){return verifyGridIntegrity();});
	}
	if (!_mm256_testz_si256(antennaMask, antennaMask)){
		update32Antennas(pos, antennaMask);
  	ADD_CHECK([this](){return verifyGridIntegrity();});
	}
  
  // sprouts and seeds are never energy transfer sources; seeds are passive targets
  // that stockpile energy until they sprout
  __m256i noTransferMask = _mm256_or_si256(_mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SPROUT)),
                                           _mm256_cmpeq_epi8(cluster.type, _mm256_set1_epi8(SEED)));
  do32CellEnergyTransfers(pos, _mm256_andnot_si256(noTransferMask, toUpdate));
  ADD_CHECK([this](){return verifyGridIntegrity();});

	cluster.updated = _mm256_set1_epi8(sc::UPDATED_FLAG);
}

void Block::do32CellEnergyTransfers(sf::Vector2i pos, __m256i updateMask) {
  if (_mm256_testz_si256(updateMask, updateMask)) {
    return;
  }

  CellCluster &cells = getCluster(pos);
  CellCluster &cellsAbove = getCluster(pos + sf::Vector2i{0, 1});
  CellCluster &cellsBelow = getCluster(pos + sf::Vector2i{0, -1});
  _mm_prefetch((const char *)&cellsAbove.newEnergy, _MM_HINT_T0);
  _mm_prefetch((const char *)&cellsBelow.newEnergy, _MM_HINT_T0);

  __m256i ZERO = _mm256_setzero_si256();
  
  __m256i zeroEnergyDirs = _mm256_and_si256(_mm256_cmpeq_epi8(cells.energyDir, ZERO), updateMask);
  cells.energyDir = _mm256_blendv_epi8(cells.energyDir, cells.parent, zeroEnergyDirs);

  int redirectedMask = _mm256_movemask_epi8(_mm256_and_si256(zeroEnergyDirs, _mm256_cmpgt_epi8(cells.parent, ZERO)));
  while (redirectedMask) {
    int i = __builtin_ctz(redirectedMask);
    redirectedMask &= redirectedMask - 1;
    sf::Vector2i cellPos = pos + sf::Vector2i{i, 0};
    char parentDir = getCluster(cellPos).lParent[cellPos.x % 32];
    sf::Vector2i parentPos = wrapToBlockDim(cellPos + offsetFromBitmask(parentDir));
    getCluster(parentPos).lEnergyDir[parentPos.x % 32] &= ~oppositeDirectionBitmask(parentDir);
  }

  __m256i energyTransferBitmasks = _mm256_blendv_epi8(ZERO, cells.energyDir, updateMask);

  if (_mm256_testz_si256(energyTransferBitmasks, energyTransferBitmasks)) {
    return; // no cell in this cluster transfers energy this tick
  }

  // 32 bit integers
  __m256i energyTransferCounts[4];
  {
    // popcount(energyTransferBitmask)
    __m256i EverySecondBit = _mm256_set1_epi8(0b0101);
    __m256i EverySecondGroupOf2Bits = _mm256_set1_epi8(0b0011);
    __m256i n = energyTransferBitmasks;
    n = _mm256_sub_epi8(n, _mm256_and_si256(_mm256_srli_epi32(n, 1), EverySecondBit));
    __m256i epu8Result = _mm256_add_epi8(_mm256_and_si256(n, EverySecondGroupOf2Bits), _mm256_and_si256(_mm256_srli_epi32(n, 2), EverySecondGroupOf2Bits));
    expand_32_bytes_unsigned(epu8Result, energyTransferCounts[0],energyTransferCounts[1], energyTransferCounts[2], energyTransferCounts[3]);
  }

  // 32 bit floats eqaual to 1 for transfer and 0 for no transfer arranged in
  // ((above, below, left, right), ...)
  __m256 energyTransferMasks[16];
  {
    __m256i ABOVEBIT = _mm256_set1_epi8(sc::ABOVEBIT);
    __m256i BELOWBIT = _mm256_set1_epi8(sc::BELOWBIT);
    __m256i LEFTBIT = _mm256_set1_epi8(sc::LEFTBIT);
    __m256i RIGHTBIT = _mm256_set1_epi8(sc::RIGHTBIT);
    __m256i ONE = _mm256_set1_epi8(1);

    __m256i epu8ResultAbove = _mm256_srli_epi32(_mm256_and_si256(ABOVEBIT, energyTransferBitmasks), __builtin_ctz(sc::ABOVEBIT));
    __m256i epu8ResultBelow = _mm256_srli_epi32(_mm256_and_si256(BELOWBIT, energyTransferBitmasks), __builtin_ctz(sc::BELOWBIT));
    __m256i epu8ResultLeft = _mm256_srli_epi32(_mm256_and_si256(LEFTBIT, energyTransferBitmasks), __builtin_ctz(sc::LEFTBIT));
    __m256i epu8ResultRight = _mm256_srli_epi32(_mm256_and_si256(RIGHTBIT, energyTransferBitmasks), __builtin_ctz(sc::RIGHTBIT));

    __m256i *masks = (__m256i *)energyTransferMasks;
    expand_32_bytes_unsigned(epu8ResultAbove, masks[0], masks[4], masks[8], masks[12]);
    expand_32_bytes_unsigned(epu8ResultBelow, masks[1], masks[5], masks[9], masks[13]);
    expand_32_bytes_unsigned(epu8ResultLeft, masks[2], masks[6], masks[10], masks[14]);
    expand_32_bytes_unsigned(epu8ResultRight, masks[3], masks[7], masks[11], masks[15]);

    for (__m256 &mask : energyTransferMasks) {
      mask = _mm256_cvtepi32_ps(_mm256_castps_si256(mask));
    }
  }

  for (int i = 0; i < 4; ++i) {
    __m256 countFloat = _mm256_cvtepi32_ps(energyTransferCounts[i]);
    __m256 transferableEnergy = _mm256_max_ps(_mm256_sub_ps(cells.energy[i], _mm256_set1_ps(sc::CELL_ENERGY_TRANSFER_BUFFER)), _mm256_setzero_ps());
    static const __m256 transferReciprocalTable = _mm256_setr_ps(0.0f, 1.0f, 0.5f, 1.0f/3.0f, 0.25f, 0.0f, 0.0f, 0.0f);
    __m256 energyTransferAmounts = _mm256_mul_ps(transferableEnergy, _mm256_permutevar8x32_ps(transferReciprocalTable, energyTransferCounts[i]));
    cells.newEnergy[i] = _mm256_sub_ps(cells.newEnergy[i], _mm256_mul_ps(countFloat, energyTransferAmounts));

    // above
    {
      __m256 maskedEnergyTransferAmounts = _mm256_mul_ps(energyTransferAmounts, energyTransferMasks[i * 4]);
      cellsAbove.newEnergy[i] = _mm256_add_ps(maskedEnergyTransferAmounts, cellsAbove.newEnergy[i]);
    }
    // below
    {
      __m256 maskedEnergyTransferAmounts = _mm256_mul_ps(energyTransferAmounts, energyTransferMasks[i * 4 + 1]);
      cellsBelow.newEnergy[i] = _mm256_add_ps(maskedEnergyTransferAmounts, cellsBelow.newEnergy[i]);
    }
    // left
    {
      __m256 maskedEnergyTransferAmounts = _mm256_mul_ps(energyTransferAmounts, energyTransferMasks[i * 4 + 2]);
      __m256 rightShifted = _mm256_loadu_ps((float *)&cells.newEnergy[i] - 1);
      if (i == 0) {
        int tmp = _mm256_extract_epi32(_mm256_castps_si256(maskedEnergyTransferAmounts), 0);
        CellCluster &lCluster = getCluster(pos + sf::Vector2i{-1, 0});
        ((float *)lCluster.newEnergy)[31] += *(float *)&tmp;
        maskedEnergyTransferAmounts = _mm256_castsi256_ps(_mm256_insert_epi32(_mm256_castps_si256(maskedEnergyTransferAmounts), 0, 0));
      }
      rightShifted = _mm256_add_ps(maskedEnergyTransferAmounts, rightShifted);
      _mm256_storeu_ps((float *)&cells.newEnergy[i] - 1, rightShifted);
    }
    // right
    {
      __m256 maskedEnergyTransferAmounts = _mm256_mul_ps(energyTransferAmounts, energyTransferMasks[i * 4 + 3]);
      __m256 leftShifted = _mm256_loadu_ps((float *)&cells.newEnergy[i] + 1);
      if (i == 3) {
        int tmp = _mm256_extract_epi32(_mm256_castps_si256(maskedEnergyTransferAmounts), 7);
        CellCluster &rCluster = getCluster(pos + sf::Vector2i{32, 0});
        ((float *)rCluster.newEnergy)[0] += *(float *)&tmp;
        maskedEnergyTransferAmounts = _mm256_castsi256_ps(_mm256_insert_epi32(_mm256_castps_si256(maskedEnergyTransferAmounts), 0, 7));
      }
      leftShifted = _mm256_add_ps(maskedEnergyTransferAmounts, leftShifted);
      _mm256_storeu_ps((float *)&cells.newEnergy[i] + 1, leftShifted);
    }
  }
}

void Block::prefetchSproutGenome(sf::Vector2i pos) {
  GenomeSlot slot = cellGenomeSlots[pos.x + pos.y * sc::BLOCK_DIM.x];
  const char *genPtr = (const char *)&genome(slot.genomeIdx).genes[slot.nextGen];
  _mm_prefetch(genPtr, _MM_HINT_T0);
  _mm_prefetch(genPtr + 64, _MM_HINT_T0);
}

void Block::updateSprout(sf::Vector2i pos) {
  ADD_CHECK([&](){return verifyGridIntegrity();});
  
  CellCluster& cluster = getCluster(pos);
  size_t sproutInd = pos.x + pos.y * sc::BLOCK_DIM.x;

  char parentBitmask = cluster.lParent[pos.x % 32];
  parentBitmask = std::max(parentBitmask, (char)1);
  sf::Vector2i forward = offsetFromBitmask(oppositeDirectionBitmask(parentBitmask));
  sf::Vector2i rightD = forward.perpendicular();

  GenomeSlot sproutSlot = cellGenomeSlots[sproutInd];
  const uint32_t sproutGenomeIdx = sproutSlot.genomeIdx;
  // acquire pairs with addGenome's release store; guarantees the page holding
  // sproutGenomeIdx is visible and stable
  const uint32_t liveGenomeCount = genomeCount.load(std::memory_order_acquire);
  ADD_CHECK(sproutGenomeIdx < liveGenomeCount);
  Gen currentGen = genome(sproutGenomeIdx).genes[sproutSlot.nextGen];

  sf::Vector2i mainOffset;
  sf::Vector2i rightOffset;
  sf::Vector2i leftOffset;
  switch (currentGen.growDirection) {
    case GrowDirection::LEFT:
      mainOffset = -rightD;
      rightOffset = forward;
      leftOffset = -forward;
      break;
    case GrowDirection::RIGHT:
      mainOffset = rightD;
      rightOffset = -forward;
      leftOffset = forward;
      break;
    case GrowDirection::FORWARD:
    default:
      mainOffset = forward;
      rightOffset = rightD;
      leftOffset = -rightD;
      break;
  }

  struct BranchTarget {
    sf::Vector2i pos;
    CellCluster* clust;
    GenomeSlot* slot;
    CellType spec;
    sf::Vector2i offset;
  };

  sf::Vector2i mainP = wrapToBlockDim(pos + mainOffset);
  sf::Vector2i rightP = wrapToBlockDim(pos + rightOffset);
  sf::Vector2i leftP = wrapToBlockDim(pos + leftOffset);

  BranchTarget targets[3] = {
    {mainP, &getCluster(mainP), &cellGenomeSlots[mainP.x + sc::BLOCK_DIM.x * mainP.y], SPROUT, mainOffset},
    {rightP, &getCluster(rightP), &cellGenomeSlots[rightP.x + sc::BLOCK_DIM.x * rightP.y], currentGen.right, rightOffset},
    {leftP, &getCluster(leftP), &cellGenomeSlots[leftP.x + sc::BLOCK_DIM.x * leftP.y], currentGen.left, leftOffset},
  };

  float &currentCellEnergy = cluster.lEnergy[pos.x%32];

  int stimulusResponse = -1;
  float soilEnergy = cluster.lSoilEnergy[pos.x % 32];
  float organicMatter = cluster.lSoilOrganicMatter[pos.x % 32];
  for (const StimulusResponse &sr : currentGen.stimulusResponses) {
    if (soilEnergy >= sr.soilEnergyMin && soilEnergy <= sr.soilEnergyMax &&
        organicMatter >= sr.organicMatterMin && organicMatter <= sr.organicMatterMax &&
        currentCellEnergy >= sr.selfEnergyMin && currentCellEnergy <= sr.selfEnergyMax) {
      stimulusResponse = sr.response;
      break;
    }
  }

  uint32_t numCreatedCells = 1 + (currentGen.right != NONE) + (currentGen.left != NONE);
  float energyExpended = currentCellEnergy * sc::SPROUT_ENERGY_EXPENDITURE_FRACTION;
  float creationCost = sc::CELL_INITIAL_ENERGY * numCreatedCells;

  uint32_t lifetimeShare = energyExpended / (sc::ENERGY_EXPENDED_PER_LIFETIME[currentGen.left] + sc::ENERGY_EXPENDED_PER_LIFETIME[currentGen.right] + sc::ENERGY_EXPENDED_PER_LIFETIME[BRANCH]) + 1;

  bool blocked = lifetimeShare < sc::MIN_INITIAL_LIFETIME || currentCellEnergy < energyExpended + creationCost;
  for (const BranchTarget &target : targets) {
    CellType targetType = target.clust->lType[target.pos.x % 32];
    if (targetType == BRANCH || (targetType && target.spec != NONE && target.spec != SPROUT)) {
      blocked = true;
    }
  }

  if (blocked) {
    size_t failGenInd = stimulusResponse >= 0 ? (size_t)stimulusResponse : (size_t)currentGen.nextGenFail;
    cellGenomeSlots[sproutInd].nextGen = (uint32_t)failGenInd;

    // a blocked sprout ejects a seed forward: the seed flies through empty cells,
    // destroys non-branch cells on impact and sprouts there immediately (it has no
    // parent connection); branches stop it, in which case it sprouts right before them
    if (currentCellEnergy >= sc::SEED_EJECT_COST && targets[0].clust->lType[targets[0].pos.x % 32] != BRANCH) {
      CellType mainTargetType = targets[0].clust->lType[targets[0].pos.x % 32];
      if (mainTargetType != NONE) {
        ADD_CHECK([&](){return verifyGridIntegrity();});
        kill(targets[0].pos, OVERGROWN);
        ADD_CHECK([&](){return verifyGridIntegrity();});
      }
      activateCellTarget(targets[0].pos);
      size_t ti = targets[0].pos.x % 32;
      targets[0].clust->lType[ti] = mainTargetType == NONE ? SEED : SPROUT;
      targets[0].clust->lEnergyDir[ti] = mainTargetType == NONE ? bitmaskFromOffset(mainOffset) : 0;
      targets[0].clust->lEnergy[ti] = sc::SEED_EJECT_COST;
      targets[0].clust->lnewEnergy[ti] = sc::SEED_EJECT_COST;
      targets[0].clust->lParent[ti] = 0;
      targets[0].clust->lTimeToLive[ti] = sc::MAX_CELL_LIFETIME;
      targets[0].clust->lUpdated[ti] = sc::UPDATED_FLAG;
      *targets[0].slot = {sproutGenomeIdx, uint32_t(failGenInd)};
      currentCellEnergy -= sc::SEED_EJECT_COST;
      cluster.lnewEnergy[pos.x % 32] -= sc::SEED_EJECT_COST;

#ifdef COLLECT_STATS
      stats.energyConsumed[CELL_CREATION] += sc::SEED_EJECT_COST;
      ++stats.cellsProduced[SEED];
#endif
    }
    return;
  }

#ifdef COLLECT_STATS
  stats.energyConsumed[SPROUT_GENOME_EXECUTION] += energyExpended;
  stats.energyConsumed[CELL_CREATION] += creationCost;
  ++stats.cellsProduced[BRANCH];
  ++stats.cellsProduced[SPROUT];
  if (currentGen.right) {
    ++stats.cellsProduced[currentGen.right];
  }
  if (currentGen.left) {
    ++stats.cellsProduced[currentGen.left];
  }
#endif

  for (const BranchTarget &target : targets) {
    if (target.spec == NONE) {
      continue;
    }
    if (target.clust->lType[target.pos.x % 32]) {
      ADD_CHECK([&](){return verifyGridIntegrity();});
      kill(target.pos, OVERGROWN);
      ADD_CHECK([&](){return verifyGridIntegrity();});
    }
    activateCellTarget(target.pos);
  }
  
  size_t nextGenInd = stimulusResponse >= 0 ? (size_t)stimulusResponse : currentGen.nextGenSuccess;

  {
    BranchTarget &target = targets[0];
    target.clust->lnewEnergy[target.pos.x % 32] = currentCellEnergy - energyExpended - creationCost;
    target.clust->lParent[target.pos.x % 32] = bitmaskFromOffset(-mainOffset);
    *target.slot = {sproutGenomeIdx, uint32_t(nextGenInd)};
    target.clust->lTimeToLive[target.pos.x % 32] = sc::MAX_CELL_LIFETIME;
    target.clust->lType[target.pos.x % 32] = SPROUT;
    target.clust->lEnergyDir[target.pos.x % 32] = 0;
    target.clust->lUpdated[target.pos.x % 32] = sc::UPDATED_FLAG;
  }

  cluster.lType[pos.x % 32] = BRANCH;
  cluster.lTimeToLive[pos.x % 32] = sc::MAX_CELL_LIFETIME;
  currentCellEnergy = sc::CELL_INITIAL_ENERGY;
  cluster.lnewEnergy[pos.x % 32] = sc::CELL_INITIAL_ENERGY;
  cluster.lEnergyDir[pos.x % 32] = bitmaskFromOffset(mainOffset);

  for (int i = 1; i < 3; ++i) {
    BranchTarget &target = targets[i];
    if (target.spec == NONE) {
      continue;
    }
    CellType &targetType = target.clust->lType[target.pos.x % 32];
    targetType = target.spec;
    target.clust->lEnergy[target.pos.x % 32] = sc::CELL_INITIAL_ENERGY;
    target.clust->lnewEnergy[target.pos.x % 32] = sc::CELL_INITIAL_ENERGY;
    target.clust->lParent[target.pos.x % 32] = bitmaskFromOffset(-target.offset);
    target.clust->lTimeToLive[target.pos.x % 32] = (target.spec == SPROUT || target.spec == SEED) ? sc::MAX_CELL_LIFETIME : lifetimeShare;
    target.clust->lUpdated[target.pos.x % 32] = sc::UPDATED_FLAG;
    if (target.spec == SPROUT) {
      cluster.lEnergyDir[pos.x % 32] |= bitmaskFromOffset(target.offset);
      target.clust->lEnergyDir[target.pos.x % 32] = 0;
#ifdef NDEBUG
      std::ranlux48 &rng = threadRng();
#else
      std::ranlux48 &rng = randomState;
#endif
      std::pair<int, Gen> mutations[sc::GENOME_SIZE];
      size_t mutationCount = 0;
      if (computeMutations(rng, mutations, mutationCount)) {
        Genome childGenome = genome(sproutGenomeIdx);
        for (size_t m = 0; m < mutationCount; ++m) {
          childGenome.genes[mutations[m].first] = mutations[m].second;
        }
        *target.slot = {addGenome(std::move(childGenome)), uint32_t(nextGenInd)};
      } else {
        *target.slot = {sproutGenomeIdx, uint32_t(nextGenInd)};
      }
    } else if (target.spec == SEED) {
      // attached seeds are dormant: the parent branch feeds them through its
      // energyDir until they get disconnected and sprout on their own
      cluster.lEnergyDir[pos.x % 32] |= bitmaskFromOffset(target.offset);
      target.clust->lEnergyDir[target.pos.x % 32] = 0;
      *target.slot = {sproutGenomeIdx, uint32_t(nextGenInd)};
    } else {
      target.clust->lEnergyDir[target.pos.x % 32] = bitmaskFromOffset(-target.offset);
    }
  }
}

// seeds with a parent are dormant energy targets; parentless (ejected) seeds fly
// forward one cell per tick, destroying non-branch cells on impact and turning into
// sprouts immediately since nothing connects them to a parent organism
void Block::updateSeed(sf::Vector2i pos) {
  CellCluster& cluster = getCluster(pos);
  size_t i = pos.x % 32;
  size_t selfInd = pos.x + pos.y * sc::BLOCK_DIM.x;

  if (cluster.lParent[i]) {
    return;
  }

  char dir = cluster.lEnergyDir[i];

  if (!dir) {
    // lost flight direction: sprout where the seed sits
    cluster.lType[i] = SPROUT;
    cluster.lTimeToLive[i] = sc::MAX_CELL_LIFETIME;
    cluster.lUpdated[i] = sc::UPDATED_FLAG;
#ifdef COLLECT_STATS
    ++stats.cellsProduced[SPROUT];
#endif
    return;
  }

  sf::Vector2i targetPos = wrapToBlockDim(pos + offsetFromBitmask(dir));
  CellCluster& targetClust = getCluster(targetPos);
  size_t ti = targetPos.x % 32;
  CellType targetType = targetClust.lType[ti];

  if (targetType == BRANCH) {
    // branches stop seeds: sprout right before them
    cluster.lType[i] = SPROUT;
    cluster.lTimeToLive[i] = sc::MAX_CELL_LIFETIME;
    cluster.lUpdated[i] = sc::UPDATED_FLAG;
    cluster.lEnergyDir[i] = 0;
#ifdef COLLECT_STATS
    ++stats.cellsProduced[SPROUT];
#endif
    return;
  }

  if (targetType != NONE) {
    ADD_CHECK([&](){return verifyGridIntegrity();});
    kill(targetPos, OVERGROWN);
    ADD_CHECK([&](){return verifyGridIntegrity();});
  }

  activateCellTarget(targetPos);

  float energy = cluster.lEnergy[i];
  float newEnergy = cluster.lnewEnergy[i];
  GenomeSlot slot = cellGenomeSlots[selfInd];

  targetClust.lType[ti] = targetType == NONE ? SEED : SPROUT;
  targetClust.lEnergyDir[ti] = targetType == NONE ? dir : 0;
  targetClust.lEnergy[ti] = energy;
  targetClust.lnewEnergy[ti] = newEnergy;
  targetClust.lParent[ti] = 0;
  targetClust.lTimeToLive[ti] = sc::MAX_CELL_LIFETIME;
  targetClust.lUpdated[ti] = sc::UPDATED_FLAG;
  cellGenomeSlots[targetPos.x + targetPos.y * sc::BLOCK_DIM.x] = slot;

  cluster.lType[i] = NONE;
  cluster.lEnergy[i] = 0;
  cluster.lnewEnergy[i] = 0;
  cluster.lParent[i] = 0;
  cluster.lEnergyDir[i] = 0;

#ifdef COLLECT_STATS
  if (targetType != NONE) {
    ++stats.cellsProduced[SPROUT];
  }
#endif
}

void Block::update32Leafs(sf::Vector2i pos, __m256i leafMask) {
  __m256 leafEnergyGenA = _mm256_set1_ps(sc::LEAF_TICK_BASE_ENERGY_GEN);
  __m256 leafEnergyGenInc = _mm256_set1_ps((sc::LEAF_TICK_MAX_ENERGY_GEN - sc::LEAF_TICK_BASE_ENERGY_GEN)/sc::LETHAL_ORGANIC_MATTER);

  __m256i expandedMasks[4];
  expand_32_bytes_signed(leafMask, expandedMasks[0], expandedMasks[1], expandedMasks[2], expandedMasks[3]);

  CellCluster &cells = getCluster(pos);

  for (int i = 0; i < 4; ++i) {
    __m256 leafEnergyGen = _mm256_add_ps(leafEnergyGenA, _mm256_mul_ps(leafEnergyGenInc, cells.soilOrganicMatter[i]));
    __m256 leafEnergyGenMasked = _mm256_blendv_ps(_mm256_setzero_ps(), leafEnergyGen, _mm256_castsi256_ps(expandedMasks[i]));
    cells.energy[i] = _mm256_add_ps(cells.energy[i], leafEnergyGenMasked);
    cells.newEnergy[i] = _mm256_add_ps(cells.newEnergy[i], leafEnergyGenMasked);
#ifdef COLLECT_STATS
    stats.energyGenerated[LEAF] += hsum256_ps(leafEnergyGenMasked);
#endif
  }
}

void Block::update32Roots(sf::Vector2i pos, __m256i rootMask) {
  CellCluster &cluster = getCluster(pos);

  __m256 depletionFraction = _mm256_set1_ps(sc::ROOT_SOIL_TICK_DEPLETION_FRACTION);
  __m256 efficiency = _mm256_set1_ps(sc::ROOT_EFFICIENCY);

  __m256 expandedMasks[4];
  __m256i *_masks = (__m256i *)expandedMasks;
  expand_32_bytes_signed(rootMask, _masks[0], _masks[1], _masks[2], _masks[3]);

  for (int i = 0; i < 4; ++i) {
    __m256 depletionFractionMasked = _mm256_blendv_ps(_mm256_setzero_ps(), depletionFraction, expandedMasks[i]);
    __m256 depletionAmount = _mm256_mul_ps(depletionFractionMasked, cluster.soilOrganicMatter[i]);

    cluster.soilOrganicMatter[i] = _mm256_sub_ps(cluster.soilOrganicMatter[i], depletionAmount);

    __m256 generatedEnergy = _mm256_mul_ps(efficiency, depletionAmount);
    cluster.energy[i] = _mm256_add_ps(cluster.energy[i], generatedEnergy);
    cluster.newEnergy[i] = _mm256_add_ps(cluster.newEnergy[i], generatedEnergy);
#ifdef COLLECT_STATS
    stats.energyGenerated[ROOT] += hsum256_ps(generatedEnergy);
#endif
  }
}

void Block::update32Antennas(sf::Vector2i pos, __m256i antennaMask) {
  CellCluster &cluster = getCluster(pos);

  __m256 depletionFraction = _mm256_set1_ps(sc::ANTENNA_SOIL_TICK_DEPLETION_FRACTION);
  __m256 efficiency = _mm256_set1_ps(sc::ANTENNA_EFFICIENCY);

  __m256 expandedMasks[4];
  __m256i *_masks = (__m256i *)expandedMasks;
  expand_32_bytes_signed(antennaMask, _masks[0], _masks[1], _masks[2], _masks[3]);

  for (int i = 0; i < 4; ++i) {
    __m256 depletionFractionMasked = _mm256_blendv_ps(_mm256_setzero_ps(), depletionFraction, expandedMasks[i]);
    __m256 depletionAmount = _mm256_mul_ps(depletionFractionMasked, cluster.soilEnergy[i]);

    cluster.soilEnergy[i] = _mm256_sub_ps(cluster.soilEnergy[i], depletionAmount);

    __m256 generatedEnergy = _mm256_mul_ps(efficiency, depletionAmount);
    cluster.energy[i] = _mm256_add_ps(cluster.energy[i], generatedEnergy);
    cluster.newEnergy[i] = _mm256_add_ps(cluster.newEnergy[i], generatedEnergy);
#ifdef COLLECT_STATS
    stats.energyGenerated[ANTENNA] += hsum256_ps(generatedEnergy);
#endif
  }
}

void Block::kill(sf::Vector2i pos, DeathCause cause) {
  // death energy lands in soilEnergy, which is evolved lazily; make sure this cluster's
  // soil is current before adding to it
  evolveSoilToTick(size_t(pos.x + pos.y * sc::BLOCK_DIM.x) / 32);
  CellType &selfType = ((CellType *)&getCluster(pos).type)[pos.x % 32];
  CellType persistentSelfType = selfType;

  assert(selfType);

#ifdef COLLECT_STATS
  ++stats.deaths[cause][persistentSelfType];
#endif

  selfType = NONE;
  char persistentParent = ((char *)&getCluster(pos).parent)[pos.x % 32];
  getCluster(pos).lEnergyDir[pos.x % 32] = 0;
  getCluster(pos).lParent[pos.x % 32] = 0;
  getCluster(pos).lSoilEnergy[pos.x % 32] += sc::CELL_DEATH_BASE_ENERGY + sc::CELL_DEATH_ENERGY_INTO_SOIL_ENERGY_FRACTION * getCluster(pos).lEnergy[pos.x%32];
  getCluster(pos).lSoilOrganicMatter[pos.x % 32] += sc::CELL_DEATH_ORGANIC_MATTER + sc::CELL_DEATH_ENERGY_INTO_ORGANIC_MATTER_FRACTION * getCluster(pos).lEnergy[pos.x%32];

	if (persistentSelfType == SPROUT || persistentSelfType == ROOT){
	  constexpr sf::Vector2i surroundOffs[9] = {{-1, 1},  {0, 1},  {1, 1}, {-1, 0},  {0, 0},  {1, 0}, {-1, -1}, {0, -1}, {1, -1}};
  	float sum = 0;
  	for (const sf::Vector2i &o : surroundOffs) {
    	sf::Vector2i _pos = wrapToBlockDim(pos + o);
    	sum += getCluster(_pos).lSoilOrganicMatter[_pos.x % 32];
  	}
  	float avg = sum / 9;
  	for (const sf::Vector2i &o : surroundOffs) {
    	sf::Vector2i _pos = wrapToBlockDim(pos + o);
    	getCluster(_pos).lSoilOrganicMatter[_pos.x % 32] = avg;
  	}
	}
  
  if (persistentSelfType == SPROUT && persistentParent){
    redirectQueues[threadLocalWorkerIndex].push_back({pos, persistentParent});
  }
  
  // possibly redundant
  constexpr sf::Vector2i adjacentOffs[4] = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
  for (const sf::Vector2i &o : adjacentOffs){
    sf::Vector2i _pos = wrapToBlockDim(pos + o);
    CellCluster& clust = getCluster(_pos);
    char backBit = bitmaskFromOffset(-o);
    bool wasConnectedToDeadCell = clust.lParent[_pos.x%32] & backBit;
    clust.lEnergyDir[_pos.x%32] &= ~backBit;
    clust.lParent[_pos.x%32] &= ~backBit;
    if (wasConnectedToDeadCell && clust.lType[_pos.x%32] == SEED){
      // a seed disconnected from its parent sprouts immediately
      clust.lType[_pos.x%32] = SPROUT;
      clust.lEnergyDir[_pos.x%32] = 0;
      clust.lTimeToLive[_pos.x%32] = sc::MAX_CELL_LIFETIME;
#ifdef COLLECT_STATS
      ++stats.cellsProduced[SPROUT];
#endif
    }
  }
}

void Block::redirectEnergyToParent(sf::Vector2i pos, char parent){
  size_t counter = 0; // also guards against hangs on corrupted chains in release builds
  while (parent) {
		++counter;
    pos = wrapToBlockDim(pos + offsetFromBitmask(parent));
		char& energyDir = getCluster(pos).lEnergyDir[pos.x%32];
		energyDir &= ~oppositeDirectionBitmask(parent);
		if (!energyDir){
			parent = getCluster(pos).lParent[pos.x% 32];
	  	energyDir = parent;
		}
		else {
		  break;
		}
		ADD_CHECK(counter < sc::BLOCK_CELL_COUNT);
		if (counter >= sc::BLOCK_CELL_COUNT) {
		  break;
		}
  }
#ifdef COLLECT_STATS
  stats.redirectChainLengths.record(counter);
#endif
}

#ifdef COLLECT_STATS
void Block::sampleOrganismSizes() {
  if (organismVisitStamp.size() != sc::BLOCK_CELL_COUNT) {
    organismVisitStamp.assign(sc::BLOCK_CELL_COUNT, 0);
  }
  uint32_t generation = ++organismSampleGeneration;
  organismStack.clear();
  
  constexpr std::array<std::pair<char, sf::Vector2i>, 4> directions = {{
    {sc::ABOVEBIT, sf::Vector2i{0, 1}},
    {sc::BELOWBIT, sf::Vector2i{0, -1}},
    {sc::LEFTBIT, sf::Vector2i{-1, 0}},
    {sc::RIGHTBIT, sf::Vector2i{1, 0}},
  }};
  
  for (uint32_t start = 0; start < sc::BLOCK_CELL_COUNT; ++start) {
    if (organismVisitStamp[start] == generation) {
      continue;
    }
    organismVisitStamp[start] = generation;
    sf::Vector2i startPos{(int)(start % sc::BLOCK_DIM.x), (int)(start / sc::BLOCK_DIM.x)};
    if (!getCluster(startPos).lType[startPos.x % 32]) {
      continue;
    }
    organismStack.push_back(start);
    uint64_t organismSize = 0;
    while (!organismStack.empty()) {
      uint32_t idx = organismStack.back();
      organismStack.pop_back();
      ++organismSize;
      sf::Vector2i pos{(int)(idx % sc::BLOCK_DIM.x), (int)(idx / sc::BLOCK_DIM.x)};
      CellCluster &cluster = getCluster(pos);
      size_t i = pos.x % 32;
      for (const auto &[bit, offset] : directions) {
        sf::Vector2i nPos = wrapToBlockDim(pos + offset);
        CellCluster &nCluster = getCluster(nPos);
        size_t ni = nPos.x % 32;
        if (!nCluster.lType[ni]) {
          continue;
        }
        char backBit = oppositeDirectionBitmask(bit);
        if (cluster.lParent[i] == bit ||
            (cluster.lEnergyDir[i] & bit) ||
            nCluster.lParent[ni] == backBit ||
            (nCluster.lEnergyDir[ni] & backBit)) {
          uint32_t nIdx = uint32_t(nPos.x + nPos.y * sc::BLOCK_DIM.x);
          if (organismVisitStamp[nIdx] != generation) {
            organismVisitStamp[nIdx] = generation;
            organismStack.push_back(nIdx);
          }
        }
      }
    }
    stats.organismSizes.record(organismSize);
  }
}
#endif

bool Block::verifyGridIntegrity() const {
  constexpr char DIR_BITS = sc::ABOVEBIT | sc::BELOWBIT | sc::LEFTBIT | sc::RIGHTBIT;
  std::vector<uint8_t> color(sc::BLOCK_CELL_COUNT, 0);

  auto cellPos = [](uint32_t idx) {
    return sf::Vector2i{(int)(idx % sc::BLOCK_DIM.x), (int)(idx / sc::BLOCK_DIM.x)};
  };
  auto neighborIdx = [&cellPos](uint32_t idx, char dir) {
    sf::Vector2i pos = wrapToBlockDim(cellPos(idx) + offsetFromBitmask(dir));
    return (uint32_t)(pos.x + pos.y * sc::BLOCK_DIM.x);
  };
  auto parentDirOf = [&](uint32_t idx) {
    sf::Vector2i pos = cellPos(idx);
    return ((const char *)&getCluster(pos).parent)[pos.x % 32];
  };
  auto energyDirsOf = [&](uint32_t idx) {
    sf::Vector2i pos = cellPos(idx);
    if (((CellType *)&getCluster(pos).type)[pos.x % 32] == SEED &&
        !((const char *)&getCluster(pos).parent)[pos.x % 32]) {
      return (char)0;
    }
    return ((const char *)&getCluster(pos).energyDir)[pos.x % 32];
  };

  for (int x = 0; x < sc::BLOCK_DIM.x; ++x) {
    for (int y = 0; y < sc::BLOCK_DIM.y; ++y) {
      sf::Vector2i pos(x, y);
      CellType selfType = ((CellType *)&getCluster(pos).type)[pos.x % 32];
      char parent = ((char *)&getCluster(pos).parent)[pos.x % 32];

      if (selfType == SPROUT) {
        if (cellGenomeSlots[x + y * sc::BLOCK_DIM.x].genomeIdx >= genomeCount.load(std::memory_order_relaxed) && ((char *)&getCluster(pos).updated)[pos.x % 32] != sc::UPDATED_FLAG){
          return false;
        }
      }

      if(__builtin_popcount(parent) > 1){
        return false;
      }
      if (parent & ~DIR_BITS){
        return false;
      }
      char energyDirs = ((char *)&getCluster(pos).energyDir)[pos.x % 32];
      if (energyDirs & ~DIR_BITS){
        return false;
      }
      // a parentless seed's energyDir is its flight direction, not a transfer link
      bool flyingSeed = selfType == SEED && !parent;
      if (flyingSeed && __builtin_popcount(energyDirs) > 1){
        return false;
      }
      while (energyDirs && !flyingSeed) {
        char next = energyDirs & (energyDirs - 1);
        sf::Vector2i targetPos = wrapToBlockDim(pos + offsetFromBitmask(energyDirs ^ next));
        CellType targetCellType;
        targetCellType = ((CellType *)&getCluster(targetPos).type)[targetPos.x % 32];
        if(targetCellType != BRANCH && ((targetCellType != SPROUT && targetCellType != BRANCH && targetCellType != SEED) || selfType != BRANCH)){
          return false;
        }
        energyDirs = next;
      }
      if (parent) {
        sf::Vector2i parentPos = wrapToBlockDim(pos + offsetFromBitmask(parent));
        CellType targetCellType;
        targetCellType = ((CellType *)&getCluster(parentPos).type)[parentPos.x % 32];
        if(targetCellType != BRANCH){
          return false;
        }
      }
      if(std::isnan(((float *)getCluster(pos).energy)[pos.x % 32])){
        return false;
      }
    }
  }

  std::vector<uint32_t> chain;
  for (uint32_t i = 0; i < sc::BLOCK_CELL_COUNT; ++i) {
    if (color[i]) {
      continue;
    }
    chain.clear();
    uint32_t j = i;
    bool reachedRoot = false;
    while (!color[j]) {
      color[j] = 1;
      chain.push_back(j);
      char parent = parentDirOf(j);
      if (!parent) {
        reachedRoot = true;
        break;
      }
      j = neighborIdx(j, parent);
    }
    if (!reachedRoot && color[j] == 1) {
      return false;
    }
    for (uint32_t k : chain) {
      color[k] = 2;
    }
  }

  std::fill(color.begin(), color.end(), 0);
  std::vector<std::pair<uint32_t, char>> dfs;
  for (uint32_t i = 0; i < sc::BLOCK_CELL_COUNT; ++i) {
    if (color[i]) {
      continue;
    }
    color[i] = 1;
    dfs.clear();
    dfs.push_back({i, energyDirsOf(i)});
    while (!dfs.empty()) {
      uint32_t u = dfs.back().first;
      char remaining = dfs.back().second;
      if (!remaining) {
        color[u] = 2;
        dfs.pop_back();
        continue;
      }
      char bit = remaining & -remaining;
      dfs.back().second = remaining & (remaining - 1);
      uint32_t v = neighborIdx(u, bit);
      if (color[v] == 1) {
        return false;
      }
      if (!color[v]) {
        color[v] = 1;
        dfs.push_back({v, energyDirsOf(v)});
      }
    }
  }
  return true;
}

CellCluster &Block::getCluster(sf::Vector2i pos) {
  pos = wrapToBlockDim(pos);
  assert(pos.x > -1 && pos.y > -1);
  return cells[(pos.x + pos.y * sc::BLOCK_DIM.x) / 32];
}

const CellCluster &Block::getCluster(sf::Vector2i pos) const {
  pos = wrapToBlockDim(pos);
  assert(pos.x > -1 && pos.y > -1);
  return cells[(pos.x + pos.y * sc::BLOCK_DIM.x) / 32];
}
