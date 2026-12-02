// Translation unit of the Blink64b variant: the cipher (blink.cpp), the attack (attack.cpp), the
// average-case simulation of Section 6.2 (h1dim.inc), the self-tests (tests.inc) and the
// command-line modes (../common/steps.inc), all in namespace blink64b.
//
// The standard headers used by the included files are all included here first, outside the
// namespace.
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../driver.hpp"
#include "blink.cpp"
#include "attack.cpp"

namespace blink64b {
static const char *const VARIANT_NAME = "Blink64b";
#include "h1dim.inc"
#include "tests.inc"
#include "../common/steps.inc"
}  // namespace blink64b
