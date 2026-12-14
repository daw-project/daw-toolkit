// daw_stats.cpp -- Discriminative Absent Words D(X,Y): length statistics for the alignment-free DAW distances.
// Library without main, to be included by a driver (#include "daw_stats.cpp"). daw_set.cpp must be in the same folder.
//
// It is built on daw_set.cpp, which is included with DAWLIB defined (this removes only its main) and
// provides the whole algorithm: same time O(N), same memory (9N bytes, 17N with -DDAW64, input strings excluded: see daw_set.cpp),
// same -DDAW64 option for N >= 2^31.
// The only difference is the output. daw_set.cpp writes one row (d, p, length) for every DAW; this library writes nothing per
// DAW: for every length l it only counts
//     distinctCount[l]   = number of distinct DAWs of length l            (set D(X,Y))
//     occurrenceCount[l] = number of occurrences of DAWs of length l      (multiset D_M)
// These counters are all that the DAW distances ([DLT26], Sect. 6, and their multiset / thresholded variants) need:
//     delta(X,Y)       = sum over l of distinctCount[l]   / l^2
//     delta tilde(X,Y) = sum over l of occurrenceCount[l] / l^2
// The same counters also give the distances with length threshold k, delta_k and delta tilde_k, which only consider DAWs of
// length >= k: it is enough to restrict the two sums to l >= k, so any k can be chosen afterwards without recomputing D(X,Y).
//     delta_k(X,Y)       = sum over l >= k of distinctCount[l]   / l^2
//     delta tilde_k(X,Y) = sum over l >= k of occurrenceCount[l] / l^2
// This is what makes it suited to a distance matrix: m genomes need m(m-1)/2 comparisons, and for similar genomes a single
// comparison can have millions of DAWs. Here the memory beyond the arrays of daw_set.cpp is just the map of the lengths that
// occur (few, compared with N), and nothing has to be written or read back. The counters per length also give the length
// distribution of the DAWs, and they can be summed over the pairs of a dataset.

#define DAWLIB
#include "daw_set.cpp"          // Words, Unsigned, FLAG, VALUE and computeInfo
#include <map>

// Counters of one DAW length. Unsigned: 32 bit by default, 64 bit with -DDAW64 (where N, hence the counters, can exceed 2^32).
struct LengthCounters {
    Unsigned distinctCount = 0;                               // distinct DAWs of this length (set D(X,Y))
    Unsigned occurrenceCount = 0;                             // occurrences of the DAWs of this length (multiset D_M)
};

// Indexed by DAW length. A map and not a vector: for very similar genomes a length can reach millions of symbols,
// but only few lengths really occur. The lengths come out in increasing order.
using LengthStatistics = map<Unsigned, LengthCounters>;

// Fills lengthStatistics with the counters of D(X,Y).
// Optional outputs (ignored when nullptr):
//   distinctInX : number of distinct DAWs occurring in X, i.e. |D(X <- Y)| (X-specific words against Y; [DLT26], Sect. 3 & 5).
//   distinctInY : number of distinct DAWs occurring in Y, i.e. |D(Y <- X)| (Y-specific words against X).
// The scan mirrors computeDAWs in daw_set.cpp, updating the per-length counters instead of writing rows.
void computeLengthStatistics(const Words& X, const Words& Y, LengthStatistics& lengthStatistics,
                             Unsigned* distinctInX = nullptr, Unsigned* distinctInY = nullptr) {
    if(distinctInX) *distinctInX = 0;
    if(distinctInY) *distinctInY = 0;
    vector<Unsigned> info = computeInfo(X, Y);

    size_t wordStart = 0;                                     // text position of the current word
    for(size_t wordIndex = 0; wordIndex < X.size() + Y.size(); wordIndex++){
        const bool inX = wordIndex < X.size();
        const string& word = inX ? X[wordIndex] : Y[wordIndex - X.size()];
        Unsigned* distinctInCollection = inX ? distinctInX : distinctInY;
        for(size_t offsetInWord = 0; offsetInWord < word.size(); offsetInWord++){
            const Unsigned matchingStatistic = info[wordStart + offsetInWord] & VALUE;
            const Unsigned nextMatchingStatistic = info[wordStart + offsetInWord + 1] & VALUE;
            if(nextMatchingStatistic < matchingStatistic) continue;     // no DAW starts here
            // A DAW of length ms+1 starts here: it is an occurrence; it is also a new distinct DAW iff FLAG is set.
            LengthCounters& counters = lengthStatistics[matchingStatistic + 1];
            counters.occurrenceCount++;
            if(info[wordStart + offsetInWord] & FLAG){
                counters.distinctCount++;
                if(distinctInCollection) (*distinctInCollection)++;
            }
        }
        wordStart += word.size() + 1;
    }
}

// delta_k(X,Y) = sum over the distinct DAWs w with |w| >= k of 1/|w|^2, delta tilde_k(X,Y) = same sum over all the occurrences.
// Only the DAWs of length >= minimumLength (the length threshold k in delta_k / delta tilde_k) are summed: the counters per length
// are computed once and the threshold just restricts the sum. minimumLength = 1 gives all DAWs (every DAW has length >= 1), i.e. delta and delta tilde.
[[maybe_unused]] void computeDAWDistancesWithThreshold(const Words& X, const Words& Y, Unsigned minimumLength,
                                                       double& delta, double& deltaTilde) {
    LengthStatistics lengthStatistics;
    computeLengthStatistics(X, Y, lengthStatistics);
    delta = 0.0;
    deltaTilde = 0.0;
    // The lengths come out in increasing order: lower_bound jumps to the first length >= minimumLength.
    for(LengthStatistics::const_iterator it = lengthStatistics.lower_bound(minimumLength); it != lengthStatistics.end(); ++it){
        const double length = double(it->first);
        const double inverseSquare = 1.0 / (length * length);
        delta += double(it->second.distinctCount) * inverseSquare;
        deltaTilde += double(it->second.occurrenceCount) * inverseSquare;
    }
}

// delta(X,Y) = sum over the distinct DAWs of 1/|w|^2,  delta tilde(X,Y) = sum over all the occurrences of 1/|w|^2.
[[maybe_unused]] void computeDAWDistances(const Words& X, const Words& Y, double& delta, double& deltaTilde) {
    computeDAWDistancesWithThreshold(X, Y, 1, delta, deltaTilde);
}
