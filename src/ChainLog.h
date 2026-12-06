// Messages of the COMPASS chains (written for ScIGMA).
//
// The R API, Rcpp::Rcout included, may only be called from the main thread
// (Writing R Extensions, section "OpenMP support"), and the chains run in
// OpenMP threads: a chain that printed through Rcpp::Rcout could deadlock the
// R session. Each thread therefore writes its messages into its own buffer;
// compass_rcpp.cpp takes the buffer of each chain when the chain ends and
// prints the messages from the main thread, after the parallel loop.

#ifndef SCIGMA_CHAINLOG_H
#define SCIGMA_CHAINLOG_H

#include <sstream>
#include <string>

// Message buffer of the calling thread.
inline std::ostringstream& scigma_log() {
    static thread_local std::ostringstream buffer;
    return buffer;
}

// Return the messages of the calling thread and empty its buffer.
inline std::string scigma_take_log() {
    std::string text = scigma_log().str();
    scigma_log().str(std::string());
    scigma_log().clear();
    return text;
}

#endif
