# Project Structure
Global configuration can be found in the root folder while the gridLife subdirectory houses most of the code.

# BUILD
 - the premade BUILDRELEASE builds an app in Release mode with a GUI (requires SFML)
 - the premade BUILDPERFTEST builds an app in RelWithDebInfo mode without a gui (does NOT require SFML)
 - the premade BUILDDEBUG builds an app in Debug mode without a gui (does NOT require SFML); ADD_CHECKs use the usual binary search behaviour
 - the premade BUILDDEBUGCRASH builds an app in Debug mode without a gui (does NOT require SFML); ADD_CHECKs crash (abort) immediately when any check fires
 - output lands in out/[OS]/[BUILD_TYPE]/gridLife
 - if needed, cmake can be invoced manually with -DCMAKE_BUILD_TYPE:STRING=... to set build type and or -Dinteractive_sim:BOOL=true to enable the GUI and or -DGRID_CHECK_CRASH:BOOL=true to make ADD_CHECK crash immediately when any check fires and or -Dcollect_stats:BOOL=true to enable statistics collection (energy generation, energy consumption by cause, deaths by cause and cell type, produced cells by type, redirectEnergyToParent chain lengths, and organism (connected cell graph) size samples taken every sc::STATS_SAMPLE_INTERVAL ticks, both as log2-bucketed histograms; exposed through the public Block::stats member)
 
# Tests
There shall never be tests in this repository. Checks of program validity shall be added through ADD_CHECK(lambda_that_turns_void_into_bool) or ADD_CHECK(bool).
When running in Debug mode, a breakpoint can then be set on dummyFunction(), which will attempt to halt on the ADD_CHECK run before the first one that has a lambda evaluating to false.
ADD_CHECKs with bools will cause the previous ADD_CHECK to fail if supplied with false.
Alternatively, building with -DGRID_CHECK_CRASH:BOOL=true (or the premade BUILDDEBUGCRASH) makes every fired check abort the program immediately when it evaluates to false;
Collected statistics can be printed with the premade conversion to std::string, also don't worry about NONE consuming energy, it's due to decay and energy not being reset when a cell goes from something to nothing
