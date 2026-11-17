// Random number generation for the COMPASS MCMC backend.
//
// R's RNG (R::runif) is not thread-safe, and it is not tied to an explicit seed
// when the chains run in OpenMP threads. Each chain therefore uses its own
// engine, owned by the thread that runs it and seeded once per chain from the
// user-supplied seed and the chain index. The outcome of a chain depends only on
// (seed, chain index): neither on thread scheduling nor on the state of R's RNG.

#ifndef SCIGMA_RANDOM_H
#define SCIGMA_RANDOM_H

#include <cstdint>
#include <random>

// One engine per thread.
inline std::mt19937_64& scigma_engine() {
    static thread_local std::mt19937_64 engine;
    return engine;
}

// Seed the engine of the calling thread for one chain. std::seed_seq is fully
// specified by the C++ standard, so the resulting state is identical across
// standard library implementations.
inline void scigma_seed(std::uint32_t seed, std::uint32_t chain) {
    std::seed_seq sequence{seed, chain};
    scigma_engine().seed(sequence);
}

// Uniform draw in [0, 1) built from the top 53 bits of one 64-bit output.
// std::*_distribution is avoided on purpose: its output differs between
// libstdc++ and libc++.
inline double scigma_unif() {
    return static_cast<double>(scigma_engine()() >> 11) *
           (1.0 / 9007199254740992.0);
}

// Same arithmetic as the former (int)(R::runif(0, 1) * 2147483647).
inline int scigma_int31() {
    return static_cast<int>(scigma_unif() * 2147483647.0);
}

#endif
