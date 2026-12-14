// daw_set.cpp -- Discriminative Absent Words D(X,Y) of two string collections, in O(N) time and 9N bytes of working RAM
//                (17N bytes with -DDAW64), excluding the memory used by main to store X and Y.
// (N = ||X|| + ||Y|| + |X| + |Y| + 1 is the length of the concatenated text, where ||.|| is total character length and
//  |.| is the number of words; the input strings X and Y are not counted in N.)
//
// References:
//   [DLT26]   G. Castiglione, S. Mantaci, A. Restivo, G. Romana, M. Sciortino, "Efficient Computation of
//             Discriminative Absent Words for String Collections", DLT 2026, LNCS 16578, pp. 223-237, Springer, 2026.
//             DOI: 10.1007/978-3-032-28404-4_17
//   [SPIRE18] F. Garofalo, G. Rosone, M. Sciortino, D. Verzotto, "The Colored Longest Common Prefix Array Computed via
//             Sequential Scans", SPIRE 2018, LNCS 11147, pp. 153-167, Springer, 2018.
//             DOI: 10.1007/978-3-030-00479-8_13
//   [KLAA+01] T. Kasai, G. Lee, H. Arimura, S. Arikawa, K. Park, "Linear-Time Longest-Common-Prefix Computation in
//             Suffix Arrays and Its Applications", CPM 2001, LNCS 2089, pp. 181-192, Springer, 2001.
//             DOI: 10.1007/3-540-48194-X_17
//   [KMP09]   J. Karkkainen, G. Manzini, S. J. Puglisi, "Permuted Longest-Common-Prefix Array", CPM 2009,
//             LNCS 5577, pp. 181-192, Springer, 2009.
//             DOI: 10.1007/978-3-642-02441-2_17
//
// Characterization ([DLT26], Corollary 1, Algorithm 1, and Sect. 4.3):
//   A word of length ms(p) + 1 starting at text position p (with rank i in the suffix array, where ms(p) = CLCP[i])
//   is an occurrence of a DAW (multiset D_M) iff CLCP[Psi[i]] >= CLCP[i], i.e. ms(p+1) >= ms(p) ([DLT26], Lemmas 1-2).
//   Adding the second inequality CLCP[i] >= MLCP[i] ([DLT26], Lemma 2 & Corollary 1) keeps only the lexicographically
//   first suffix of each DAW block, yielding one representative per distinct DAW (set D(X,Y)).
//   - CLCP[i] (Colored LCP, [SPIRE18] Def. 2; [DLT26] Sect. 4): lcp between the i-th suffix and the closest suffix
//     (in suffix array order) of the opposite color.
//   - MLCP[i] (Merge LCP, [DLT26] Sect. 4 & Lemma 4, a special case of UcLCP in [SPIRE18] Def. 1): lcp between the
//     i-th suffix and the previous suffix of the same color (0 if there is none).
//
// Output: a DAW is reported as the triple (GSA[i], CLCP[i] + 1) = (d, p, length), where d is the index of the word
// (words of X followed by words of Y), p the starting position in that word and length = |w|. Indexes start from 0.
//   daw_m_set.txt : the multiset D_M, one row for every occurrence of a DAW.
//   daw_set.txt   : the set D(X,Y), one row for every distinct DAW (the first suffix of its block in the suffix array).
// Rows are naturally sorted by (d, p) and both files start with the header "d\tp\tlength".
//
// Usage:    ./daw_set fileX fileY [outputDirectory]         (one word per row; empty rows are ignored)
// Library:  with -DDAWLIB (or when included by daw_stats.cpp, which defines it) the main is removed, while computeInfo,
//           computeDAWs, readWords and writeDawFiles stay available: main.cpp uses writeDawFiles.
// Compile (the libsais sources are in the folder libsais/):
//           gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           g++ -O3 -std=c++17 daw_set.cpp libsais/libsais.o -o daw_set
//           (-march=native can be added to both commands for a faster, but non-portable, binary; do not use -ffast-math)
// Compile for N >= 2^31 (64 bit indexes, libsais64):
//           gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           gcc -O3 -c libsais/libsais64.c -o libsais/libsais64.o
//           g++ -O3 -std=c++17 -DDAW64 daw_set.cpp libsais/libsais64.o libsais/libsais.o -o daw_set64
//           (libsais64 calls libsais internally on small recursion levels, so both objects must be linked)
//
// The suffix array is built with libsais (I. Grebnov, SA-IS, Apache-2.0). By default indexes are 32 bit, hence N < 2^31.
// With -DDAW64 indexes are in 64 bit (libsais64) and the limit is 2^63.
//
// Memory: the peak is 9N bytes (text N + suffix array 4N + PLCP/info 4N, reached in computePLCP); with -DDAW64 it is 17N
// bytes (text N + suffix array 8N + PLCP/info 8N). The working space of libsais (buckets, whose size depends only on the
// alphabet) exists only while the suffix array is being built, when just the text and the suffix array are alive (5N bytes),
// so it does not raise the peak. (This excludes the memory used by main to store the input collections X and Y.)
//
// Differences from the data structures in [DLT26], which make the computation lighter in memory:
//  1. ONE SEPARATOR '$' for all words -- [DLT26] uses distinct end-markers $_1 < ... < $_(m+n) -- and a final '#', so
//     the text takes 1 byte per symbol (distinct markers would need 32 bit symbols as soon as |X| + |Y| + sigma >= 2^8).
//     Problem: an lcp could run past a '$' and compare letters of different words. Solution: every lcp stops at the first
//     '$' (computePLCP), yielding the exact same lcp as distinct markers because $_i and $_j never match.
//  2. BY POSITION, NOT BY RANK: the matching statistic ms(p) = CLCP[rank(p)] is stored in the cell of the text position p.
//     Psi maps rank(p) to rank(p+1), so CLCP[Psi[i]] >= CLCP[i] becomes ms(p+1) >= ms(p), two adjacent cells: no Psi, no eBWT,
//     no rank/select, and a left-to-right scan of the words that naturally writes the rows sorted by (d, p).
//  3. RUNS, NOT RMQ: [DLT26] (Sect. 4.2, Lemmas 3-4) computes CLCP and MLCP using rank/select on the color array and RMQ
//     on GLCP. Here both are evaluated by sequential scans of the suffix array by runs (maximal sets of consecutive
//     suffixes of the same color), with O(1) extra memory (see computeCLCP). MLCP is not stored explicitly: only the bit
//     CLCP[i] >= MLCP[i] is kept next to the 31 (63 with -DDAW64) bits of CLCP[i].
//  4. IN-MEMORY: unlike an eBWT-based formulation (which can use succinct / run-length compressed representations whose
//     size depends on the repetitiveness of the collection, as discussed in [DLT26] Sect. 6, or sequential external-memory
//     scans as in [SPIRE18]), this implementation keeps the explicit text and plain integer arrays in RAM (9N or 17N bytes),
//     whatever the content of the input. The scans of the suffix array and the final left-to-right scan of info are
//     sequential, while the accesses info[suffixArray[rank]] (computePLCP, computeCLCP) are random. This is fast as long
//     as everything fits in RAM (no rank/select, no Psi), though it does not scale to inputs larger than RAM.

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;

// Index = signed type of the positions and ranks of the text, Unsigned = type of the values stored in info. Chosen at compile time.
#ifdef DAW64
  #include "libsais/libsais64.h"
  using Index = int64_t;  using Unsigned = uint64_t;
  static Index buildSuffixArray(const uint8_t* text, Index* suffixArray, Index n){return libsais64(text, suffixArray, n, 0, nullptr);}
  #define INPUT_TOO_LONG "Input too long: N must be smaller than 2^63"
#else
  #include "libsais/libsais.h"
  using Index = int32_t;  using Unsigned = uint32_t;
  static Index buildSuffixArray(const uint8_t* text, Index* suffixArray, Index n){return libsais(text, suffixArray, n, 0, nullptr);}
  #define INPUT_TOO_LONG "Input too long: N must be smaller than 2^31. Recompile with -DDAW64 (requires libsais64) for larger inputs"
#endif

using Words = vector<string>;

// bit: CLCP[i] >= MLCP[i] ([DLT26], Corollary 1), i.e. the suffix is the lexicographically first one of its DAW block.
constexpr Unsigned FLAG  = Unsigned(1) << (numeric_limits<Unsigned>::digits - 1);   
constexpr Unsigned VALUE = FLAG - 1;            //the remaining bits: CLCP[i].
constexpr Unsigned NONE  = numeric_limits<Unsigned>::max();

// The color of a suffix: false if it starts in a word of X, true if it starts in a word of Y.
static bool isY(Index textPosition, Index firstPositionOfY) { return textPosition >= firstPositionOfY; }

[[noreturn]] static void fail(const string& message) {cerr << message << "\n";exit(1);}

// The text x_1 $ ... x_m $ y_1 $ ... y_n $ #, with # = 0 < $ = 1 < letters (coded 2, 3, ...).
static vector<uint8_t> concatenate(const Words& X, const Words& Y) {
    int32_t symbolCode[256] = {}, alphabetSize = 0;
    int64_t textLength = 1;
    for(const Words* collection : {&X, &Y})
        for(const string& word : *collection){
            textLength += int64_t(word.size()) + 1;
            for(unsigned char letter : word) symbolCode[letter] = 1;
        }
    for(int32_t symbol = 0; symbol < 256; symbol++)
        if(symbolCode[symbol]) symbolCode[symbol] = 2 + alphabetSize++;
    if(textLength >= numeric_limits<Index>::max()) fail(INPUT_TOO_LONG);
    if(alphabetSize > 254) fail("Alphabet too large: at most 254 symbols");

    vector<uint8_t> text;
    text.reserve(size_t(textLength));
    for(const Words* collection : {&X, &Y})
        for(const string& word : *collection){
            for(unsigned char letter : word) text.push_back(uint8_t(symbolCode[letter]));
            text.push_back(1);  //Add '$'.
        }
    text.push_back(0);  //Add '#'.
    return text;
}

// PLCP[p] = lcp between the suffix p and its predecessor in the suffix array, computed in text order with Phi and
// Kasai's argument (PLCP[p+1] >= PLCP[p] - 1). The comparison stops at the first '$' (text value 1): see point 1 above.
static vector<Unsigned> computePLCP(const vector<uint8_t>& text, const vector<Index>& suffixArray){
    const Index textLength = Index(text.size());
    vector<Unsigned> plcp(textLength);                        // first Phi, then PLCP
    plcp[suffixArray[0]] = NONE;
    // Compute Phi in-place:
    for(Index rank = 1; rank < textLength; rank++) plcp[suffixArray[rank]] = Unsigned(suffixArray[rank - 1]);
    // Compute PLCP in text order:
    for(Index position = 0, matchLength = 0; position < textLength; position++){
        if(plcp[position] == NONE){plcp[position] = 0; matchLength = 0; continue;}
        const Index predecessorPosition = Index(plcp[position]);
        while(text[position + matchLength] == text[predecessorPosition + matchLength] && text[position + matchLength] > 1) // stop at '$' (1) or '#' (0)
            matchLength++;
        plcp[position] = Unsigned(matchLength);
        if(matchLength > 0) matchLength--;
    }
    return plcp;
}

// MLCP of the suffix of rank r in a run ([DLT26], Sect. 4 & Lemma 4; special case of UcLCP in [SPIRE18], Def. 1):
// the lcp with the previous suffix of the same color.
// If r is not the first of the run, that suffix is the one of rank r-1. Otherwise it lies in the run before the previous one
// (if it exists) and the lcp is the minimum between lcp[begin] and the minimum of the previous run.
static Unsigned computeMLCP(bool isFirstOfRun, Unsigned lcp, Index closedRuns, Unsigned previousMinimum) {
    if(!isFirstOfRun) return lcp;
    return closedRuns >= 2 ? min(previousMinimum, lcp) : 0;
}

// info[p] gets CLCP in the lower (31 uint32_t or 63 uint64_t) bits and FLAG if CLCP >= MLCP (the first suffix of its DAW block).
static Unsigned pack(Unsigned clcp, Unsigned mlcp) {
    return clcp | (clcp >= mlcp ? FLAG : 0);
}

// Turns info[p] = PLCP[p] into info[p] = CLCP | FLAG, where CLCP is the matching statistic of the suffix starting at p and
// FLAG tells that CLCP >= MLCP. A run is a maximal interval [begin, end) of suffixes of the same color. With lcp[r] the lcp
// between ranks r and r-1, for a rank t in a run (rank 'end' has the opposite color):
//   CLCP[t] = max( min lcp[begin..t], min lcp[t+1..end] )     the lcp with the closest suffix of the opposite color
//                                                             ([SPIRE18], Defs. 1-2; [DLT26], Sect. 4),
//   MLCP[t] = lcp[t] if t > begin, otherwise min(lcp[begin], minimum of the previous run) if two runs precede, else 0.
// Let q be a rank of the run where m = min lcp[begin..end] is reached: CLCP is the prefix minimum before q and the suffix
// minimum from q on. Indeed, for t < q the suffix minimum is m (it contains lcp[q]) and the prefix minimum is >= m; for t >= q
// the prefix minimum is m (it contains lcp[q]) and the suffix minimum is >= m. Two scans of the run compute it with O(1)
// extra memory.
static void computeCLCP(const vector<Index>& suffixArray, vector<Unsigned>& info, Index firstPositionOfY, Index numSeparators) {
    const Index textLength = Index(suffixArray.size());
    Unsigned previousMinimum = 0;                             // min lcp[begin..end-1] of the previous run
    Index closedRuns = 0;

    for(Index runBegin = numSeparators, runEnd = 0; runBegin < textLength; runBegin = runEnd, closedRuns++){
        //run size:
        for(runEnd = runBegin + 1; runEnd < textLength &&
             isY(suffixArray[runEnd], firstPositionOfY) == isY(suffixArray[runBegin], firstPositionOfY); runEnd++){}
        const Unsigned lcpAfterRun = runEnd < textLength ? info[suffixArray[runEnd]] : 0; // lcp[runEnd] with opposite color

        //First scan: minimum of the run and rank q (rankOfMinimum) where min lcp[begin..end] is first reached.
        Unsigned runMinimum = NONE, minimumWithNext = lcpAfterRun;
        Index rankOfMinimum = runEnd;
        for(Index rank = runBegin; rank < runEnd; rank++){
            const Unsigned lcp = info[suffixArray[rank]];
            runMinimum = min(runMinimum, lcp);
            if(lcp < minimumWithNext){
                minimumWithNext = lcp;
                rankOfMinimum = rank;
            }
        }

        //Ranks before q: prefix minimum, scanning from the left.
        Unsigned prefixMinimum = NONE;
        for(Index rank = runBegin; rank < rankOfMinimum; rank++){
            const Unsigned lcp = info[suffixArray[rank]];
            prefixMinimum = min(prefixMinimum, lcp);
            info[suffixArray[rank]] = pack(prefixMinimum, computeMLCP(rank == runBegin, lcp, closedRuns, previousMinimum));
        }
        // Ranks from q on: suffix minimum, scanning from the right.
        Unsigned suffixMinimum = lcpAfterRun;
        for(Index rank = runEnd - 1; rank >= rankOfMinimum; rank--){
            const Unsigned lcp = info[suffixArray[rank]];
            info[suffixArray[rank]] = pack(suffixMinimum, computeMLCP(rank == runBegin, lcp, closedRuns, previousMinimum));
            suffixMinimum = min(suffixMinimum, lcp);
        }
        previousMinimum = runMinimum;
    }
}

// info[p] = CLCP | FLAG for every position p of the text (0 for '$' and '#'). Peak memory: text + sa + info = 9N bytes (17N with -DDAW64).
static vector<Unsigned> computeInfo(const Words& X, const Words& Y) {
    vector<uint8_t> text = concatenate(X, Y);
    const Index textLength = Index(text.size());
    Index firstPositionOfY = 0;
    for(const string& word : X) firstPositionOfY += Index(word.size()) + 1;

    vector<Index> suffixArray(textLength);
    if(buildSuffixArray(text.data(), suffixArray.data(), textLength) != 0) fail("libsais failed");
    vector<Unsigned> info = computePLCP(text, suffixArray);
    vector<uint8_t>().swap(text);                             // the text is not needed anymore

    // The suffixes starting with '#' or '$' have the smallest ranks: they are skipped.
    // A '$' has ms = 0, like CLCP[Psi[i]] for the last letter of a word.
    const Index numSeparators = Index(X.size() + Y.size()) + 1;
    for(Index rank = 0; rank < numSeparators; rank++) info[suffixArray[rank]] = 0;
    computeCLCP(suffixArray, info, firstPositionOfY, numSeparators);
    return info;
}

// A DAW of length ms(p) + 1 starts at p iff ms(p+1) >= ms(p), i.e. CLCP[Psi[i]] >= CLCP[i] (multiset D_M;
// [DLT26], Lemmas 1-2); it is distinct iff FLAG is set, i.e. CLCP[i] >= MLCP[i] (set D(X,Y); [DLT26], Corollary 1,
// Algorithm 1, and Sect. 4.3).
[[maybe_unused]] static void computeDAWs(const Words& X, const Words& Y, ostream& multiSetOut, ostream& setOut) {
    vector<Unsigned> info = computeInfo(X, Y);
    size_t wordStart = 0;                                     // text position of the current word
    for(size_t wordIndex = 0; wordIndex < X.size() + Y.size(); wordIndex++){
        const string& word = wordIndex < X.size() ? X[wordIndex] : Y[wordIndex - X.size()];
        for(size_t offsetInWord = 0; offsetInWord < word.size(); offsetInWord++){
            const Unsigned matchingStatistic = info[wordStart + offsetInWord] & VALUE;
            // For the last letter, p+1 is the '$' of the word (info 0); the final '#' keeps the index in range.
            const Unsigned nextMatchingStatistic = info[wordStart + offsetInWord + 1] & VALUE;
            if(nextMatchingStatistic >= matchingStatistic){
                const string row = to_string(wordIndex) + '\t' + to_string(offsetInWord) + '\t' +
                                   to_string(matchingStatistic + 1) + '\n';     //(d p len)
                multiSetOut << row;
                if(info[wordStart + offsetInWord] & FLAG)
                    setOut << row;
            }
        }
        wordStart += word.size() + 1;
    }
}

// One word per row; '\r' at the end of a row is removed and empty rows are ignored.
[[maybe_unused]] static Words readWords(const char* path) {
    ifstream in(path);
    if(!in) fail(string("Cannot open ") + path);
    Words words;
    for (string line; getline(in, line); ) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty()) words.push_back(line);
    }
    return words;
}

// Reads the two files of words (one word per row) and writes daw_m_set.txt (multiset D_M) and daw_set.txt (set D) in
// outputDirectory, which must already exist. Stops with an error message if a file cannot be read or created.
[[maybe_unused]] static void writeDawFiles(const string& pathX, const string& pathY, const string& outputDirectory) {
    Words X = readWords(pathX.c_str()), Y = readWords(pathY.c_str());
    if (X.empty() || Y.empty()) fail("Empty input");

    ofstream multiSetOut(outputDirectory + "/daw_m_set.txt"), setOut(outputDirectory + "/daw_set.txt");
    if (!multiSetOut || !setOut) fail("Cannot create the output files in " + outputDirectory);
    multiSetOut << "d\tp\tlength\n";
    setOut << "d\tp\tlength\n";
    computeDAWs(X, Y, multiSetOut, setOut);
    if (!multiSetOut.flush() || !setOut.flush()) fail("Write error (disk full?)");
}

#ifndef DAWLIB
int main(int argc, char** argv) {
    if (argc != 3 && argc != 4) fail(string("Use: ") + argv[0] + " fileX fileY [outputDirectory]");
    writeDawFiles(argv[1], argv[2], argc == 4 ? argv[3] : ".");
}
#endif  // DAWLIB