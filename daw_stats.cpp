// daw_stats.cpp -- Length statistics of the DAWs D(X,Y), used for the DAW distances.
// Library without main: #include "daw_stats.cpp" from a driver (daw_set.cpp must be in the same folder).
// It reuses daw_set.cpp but instead of writing one row (d, p, length) for every DAW it counts, for every length l:
//     distinctCount[l]   = number of distinct DAWs of length l       (set D(X,Y))
//     occurrenceCount[l] = number of occurrences of DAWs of length l (multiset D_M)
// The thresholded versions delta_k and delta tilde_k restrict the sums to l >= k.
//     delta_k(X,Y)       = sum over l >= k of distinctCount[l]   / l^2
//     delta tilde_k(X,Y) = sum over l >= k of occurrenceCount[l] / l^2
// delta and delta tilde are the case k = 1.
//
// Time O(N), like daw_set.cpp.

#define DAWLIB
#include "daw_set.cpp"          // Words, Unsigned, FLAG, VALUE and computeInfo
#include <map>

// Counters of one DAW length. Unsigned: 32 bit by default, 64 bit with -DDAW64 (where N, hence the counters, can exceed 2^32).
struct LengthCounters {
    Unsigned distinctCount = 0;                               // distinct DAWs of this length (set D(X,Y))
    Unsigned occurrenceCount = 0;                             // occurrences of the DAWs of this length (multiset D_M)
};

// Counters indexed by DAW length; only the lengths that occur are stored, in increasing order.
using LengthStatistics = map<Unsigned, LengthCounters>;

// Fills lengthStatistics with the counters of D(X,Y).
// Optional outputs (ignored when nullptr):
//   distinctInX : number of distinct DAWs occurring in X, i.e. |D(X <- Y)| (X-specific words against Y).
//   distinctInY : number of distinct DAWs occurring in Y, i.e. |D(Y <- X)| (Y-specific words against X).
// The scan mirrors computeDAWs in daw_set.cpp, updating the per-length counters instead of writing rows.
void computeLengthStatistics(const Words& X, const Words& Y, LengthStatistics& lengthStatistics,
                             Unsigned* distinctInX = nullptr, Unsigned* distinctInY = nullptr){
    if(distinctInX) *distinctInX = 0;
    if(distinctInY) *distinctInY = 0;
    vector<Unsigned> info = computeInfo(X, Y);
    //The counters go in a vector indexed by length (a DAW has length ms+1 <= max ms + 1): O(1) per DAW, so O(N) in total.
    Unsigned maxStatistic = 0;
    for(Unsigned value : info) maxStatistic = max(maxStatistic, value & VALUE);
    vector<LengthCounters> byLength(maxStatistic + 2);

    size_t wordStart = 0;  //text position of the current word.
    for(size_t wordIndex = 0; wordIndex < X.size() + Y.size(); wordIndex++){
        const bool inX = wordIndex < X.size();
        const string& word = inX ? X[wordIndex] : Y[wordIndex - X.size()];
        Unsigned* distinctInCollection = inX ? distinctInX : distinctInY;
        for(size_t offsetInWord = 0; offsetInWord < word.size(); offsetInWord++){
            const Unsigned matchingStatistic = info[wordStart + offsetInWord] & VALUE;
            const Unsigned nextMatchingStatistic = info[wordStart + offsetInWord + 1] & VALUE;
            if(nextMatchingStatistic < matchingStatistic) continue;     //no DAW starts here.
            //A DAW of length ms+1 starts here: it is an occurrence; it is also a new distinct DAW iff FLAG is set.
            LengthCounters& counters = byLength[matchingStatistic + 1];
            counters.occurrenceCount++;
            if(info[wordStart + offsetInWord] & FLAG){
                counters.distinctCount++;
                if(distinctInCollection) (*distinctInCollection)++;
            }
        }
        wordStart += word.size() + 1;
    }
    //Copy the lengths that occur into the map, in increasing order: each insertion at the end is O(1).
    lengthStatistics.clear();
    for(Unsigned length = 1; length < byLength.size(); length++)
        if(byLength[length].occurrenceCount > 0)
            lengthStatistics.emplace_hint(lengthStatistics.end(), length, byLength[length]);
}

//Sums over the lengths >= minimumLength.
[[maybe_unused]] void computeDAWDistancesWithThreshold(const Words& X, const Words& Y, Unsigned minimumLength,
                                                       double& delta, double& deltaTilde) {
    LengthStatistics lengthStatistics;
    computeLengthStatistics(X, Y, lengthStatistics);
    delta = 0.0;
    deltaTilde = 0.0;
    for(const pair<const Unsigned, LengthCounters>& lengthEntry : lengthStatistics){
        const Unsigned length = lengthEntry.first;
        const LengthCounters& counters = lengthEntry.second;
        if(length < minimumLength) continue;
        const double inverseSquare = 1.0 / (double(length) * double(length));
        delta += double(counters.distinctCount) * inverseSquare;
        deltaTilde += double(counters.occurrenceCount) * inverseSquare;
    }
}

// delta(X,Y) = sum over the distinct DAWs of 1/|w|^2,  delta tilde(X,Y) = sum over all the occurrences of 1/|w|^2.
[[maybe_unused]] void computeDAWDistances(const Words& X, const Words& Y, double& delta, double& deltaTilde) {
    computeDAWDistancesWithThreshold(X, Y, 1, delta, deltaTilde);
}
