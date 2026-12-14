// daw_fasta.cpp -- Discriminative Absent Words (DAWs) for all the pairs of genomes of a dataset of FASTA files.
//
// A dataset is a directory with one FASTA file per genome. For every pair (X,Y) of genomes, with X < Y in the alphabetical order of
// the names, it computes with daw_stats.cpp the number of distinct DAWs and of their occurrences for every length l. These counters
// are all that daw_distance_matrix.cpp needs to compute delta_k and delta tilde_k for any k, without recomputing the DAWs.
//
// Library:  with -DDAWFASTALIB the main is removed and runFastaDataset can be called by another driver (main.cpp).
//
// Usage:    ./daw_fasta <dataset_directory> <output_directory> [--rc] [--resume]
//   --rc      adds the reverse complement of every region to the collection, as a separate word (right after the region).
//   --resume  continues an interrupted run: the pairs already complete in the output files are not recomputed. Use the same dataset
//             and the same --rc of the interrupted run (this is not checked). The old files are kept as *.bak.
//             Without --resume the program refuses to overwrite existing output files.
//
// Compile:  gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           g++ -O3 -std=c++17 daw_fasta.cpp libsais/libsais.o -o daw_fasta
//           (daw_set.cpp and daw_stats.cpp must be in the same folder; the libsais sources in the folder libsais/)
// Compile for pairs with N >= 2^31 (64 bit indexes, libsais64):
//           gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           gcc -O3 -c libsais/libsais64.c -o libsais/libsais64.o
//           g++ -O3 -std=c++17 -DDAW64 daw_fasta.cpp libsais/libsais64.o libsais/libsais.o -o daw_fasta64
//
// Reading of the FASTA files (.fa, .fna, .fasta): a genome is a collection of words. Every maximal run of the letters A, C, G, T
// (lower case is converted to upper case) is a region, and every region is a word. A header line ('>') or any other letter (N or
// any other IUPAC code) closes the current region, so no word crosses a gap; the symbols that are not letters are ignored.
//
// Output, in <output_directory> (tab separated, with a header row):
//   pair_length_statistics.tsv  one row per (pair, length): number of distinct DAWs and of occurrences of that length.
//   completed_pairs.tsv         one row per pair (the names of the two files). It is written after the rows per length of the
//                               pair, so a pair with a row here is complete: this is what --resume looks at.
// The distances are computed afterwards by daw_distance_matrix.cpp from pair_length_statistics.tsv.
//
// Memory: all the genomes stay in RAM (twice with --rc) and, for every pair, daw_set.cpp uses 9N bytes (17N with -DDAW64), where
// N is the number of symbols of the two genomes (reverse complements included) plus their number of regions plus 1.
// Without -DDAW64 a pair must have N < 2^31.

#include "daw_stats.cpp"        // daw_set.cpp (with DAWLIB) and computeLengthStatistics; provides Words, Unsigned and fail
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <new>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;

using Total = unsigned long long;

// A genome: a name and the collection of its regions (one word each, without gaps).
struct Genome{
    string name;                  // file name without extension, e.g. "Cow" for Cow.fasta.
    string fileName;              // file name with extension, e.g. "Cow.fasta": this is what the output files report.
    Words regions;
    size_t knownBases = 0;        // total of {A,C,G,T} in the regions (reverse complements included with --rc).

    // The order of the pairs: X < Y in the alphabetical order of the names (the file name breaks the ties).
    bool operator<(const Genome& other) const{
        return name != other.name ? name < other.name : fileName < other.fileName;
    }
};

// =====================================================================
//  1. Reading of the FASTA files
// =====================================================================

static char complement(char symbol){
    switch(symbol){
        case 'A': return 'T';
        case 'T': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        default:  return symbol;
    }
}

static string reverseComplement(const string& sequence){
    string result(sequence.rbegin(), sequence.rend());
    for(char& symbol : result)
        symbol = complement(symbol);
    return result;
}

// The region becomes a word of the collection: moved, so no copy of regions of hundreds of MB. Afterwards it is empty.
static void addRegion(Genome& genome, string& region){
    genome.knownBases += region.size();
    genome.regions.push_back(move(region));
    region.clear();                                             // a moved-from string is valid but unspecified.
}

// Closes the current region: if it is not empty it becomes a word (with --rc, followed by its reverse complement as a
// separate word).
static void flushRegion(string& region, Genome& genome, bool includeReverseComplement){
    if(region.empty())
        return;
    if(includeReverseComplement){
        string reverseComplementRegion = reverseComplement(region);   // before the move, which empties region.
        addRegion(genome, region);
        addRegion(genome, reverseComplementRegion);
    }else
        addRegion(genome, region);
}

static void readFastaRegions(const string& filePath, Genome& genome, bool includeReverseComplement){
    ifstream fastaFile(filePath);
    if(!fastaFile) fail("Cannot open " + filePath);
    string currentRegion;
    string line;
    while(getline(fastaFile, line)){
        if(!line.empty() && line[0] == '>'){                    // new record: closes the current region.
            flushRegion(currentRegion, genome, includeReverseComplement);
            continue;
        }
        for(char symbol : line){
            if(!isalpha((unsigned char)symbol))                 // non-letter characters ('\r', spaces, digits, ...).
                continue;
            const char upperSymbol = char(toupper((unsigned char)symbol));
            if(upperSymbol == 'A' || upperSymbol == 'C' || upperSymbol == 'G' || upperSymbol == 'T')
                currentRegion += upperSymbol;
            else                                                // N (or another IUPAC code): closes the region.
                flushRegion(currentRegion, genome, includeReverseComplement);
        }
    }
    flushRegion(currentRegion, genome, includeReverseComplement);   // last region.
}

// Loads all the FASTA files (.fasta .fna .fa) of the directory, sorted by name: the order decides which genome is X and which
// is Y in every pair.
static vector<Genome> loadGenomesFromDirectory(const string& directoryPath, bool includeReverseComplement){
    vector<Genome> genomes;
    for(filesystem::directory_iterator entry(directoryPath); entry != filesystem::directory_iterator(); ++entry){
        if(!entry->is_regular_file())
            continue;
        string extension = entry->path().extension().string();
        for(char& symbol : extension)
            symbol = char(tolower((unsigned char)symbol));
        if(extension != ".fna" && extension != ".fasta" && extension != ".fa")
            continue;

        Genome genome;
        genome.name = entry->path().stem().string();
        genome.fileName = entry->path().filename().string();
        fprintf(stderr, "Reading %s... ", genome.name.c_str());
        readFastaRegions(entry->path().string(), genome, includeReverseComplement);
        if(genome.regions.empty()){
            fprintf(stderr, "no sequence: skipped\n");
            continue;
        }
        fprintf(stderr, "done (%zu bp, %zu regions)\n", genome.knownBases, genome.regions.size());
        genomes.push_back(move(genome));                        // move: no copy of the regions.
    }
    sort(genomes.begin(), genomes.end());
    return genomes;
}

// =====================================================================
//  2. Output files and --resume
// =====================================================================

// "fasta_x\tfasta_y" of a row of the TSV files ("" if the row has no tab).
static string pairKey(const string& row){
    const size_t firstTab = row.find('\t');
    if(firstTab == string::npos)
        return string();
    const size_t secondTab = row.find('\t', firstTab + 1);
    return secondTab == string::npos ? row : row.substr(0, secondTab);
}

// The complete pairs of a previous run: the rows of completed_pairs.tsv (written after the rows per length of the pair). A last
// row without '\n' was cut by the interruption: it is not complete.
static set<string> completedPairs(const filesystem::path& completedPath){
    set<string> done;
    ifstream file(completedPath);
    string row;
    getline(file, row);                                         // header.
    while(getline(file, row)){
        if(file.eof())
            break;
        const string key = pairKey(row);
        if(!key.empty())
            done.insert(key);
    }
    return done;
}

// Creates an output file and writes the header. With --resume the old file is kept as *.bak and the rows of the complete pairs
// are copied into the new one (the rows of an interrupted pair are dropped).
static FILE* openOutput(const filesystem::path& path, const char* header, bool resume, const set<string>& done){
    filesystem::path backupPath = path;
    backupPath += ".bak";
    const bool hasOldFile = resume && filesystem::exists(path);
    if(hasOldFile){
        filesystem::remove(backupPath);
        filesystem::rename(path, backupPath);
    }
    FILE* file = fopen(path.string().c_str(), "w");
    if(file == NULL) fail("Cannot create the file " + path.string());
    fputs(header, file);
    if(hasOldFile){
        ifstream oldFile(backupPath);
        string row;
        getline(oldFile, row);                                  // header.
        while(getline(oldFile, row))
            if(done.count(pairKey(row)))
                fprintf(file, "%s\n", row.c_str());
    }
    return file;
}

// Flushes the buffer and checks the result: without this check a full disk gives no error and the rows are lost silently.
static void checkWrite(FILE* file, const filesystem::path& path){
    if(fflush(file) != 0 || ferror(file))
        fail("Write error on " + path.string() + " (disk full?). Stopped: after freeing space restart with --resume.");
}

// =====================================================================
//  3. Run on a dataset
// =====================================================================

// Out of memory: a clear message instead of an abort. The pairs already written are complete: restart with --resume.
static void stopBecauseOutOfMemory(){
    fputs("Out of memory: stopped. Free memory (or use a smaller dataset) and restart with --resume.\n", stderr);
    exit(1);
}

static void installOutOfMemoryHandler(){
    set_new_handler(stopBecauseOutOfMemory);
}

// All the work of the program: reads the genomes of datasetDirectory, computes the DAW statistics of every pair and writes
// pair_length_statistics.tsv and completed_pairs.tsv in outputDirectory (created if it does not exist).
// Errors stop the program with a message (see fail), as in the rest of the library. Returns 0 on success.
[[maybe_unused]] static int runFastaDataset(const string& datasetDirectory, const filesystem::path& outputDirectory,
                           bool includeReverseComplement, bool resume){
    const filesystem::path completedPath = outputDirectory / "completed_pairs.tsv";
    const filesystem::path lengthsPath = outputDirectory / "pair_length_statistics.tsv";

    // Without --resume nothing is ever overwritten: this is checked before the (long) reading of the genomes.
    if(!resume && (filesystem::exists(completedPath) || filesystem::exists(lengthsPath)))
        fail(completedPath.string() + " or " + lengthsPath.string() + " already exists: use --resume, or move or delete the files.");

    const vector<Genome> genomes = loadGenomesFromDirectory(datasetDirectory, includeReverseComplement);
    if(genomes.size() < 2)
        fail("At least 2 genomes are needed in " + datasetDirectory);
    filesystem::create_directories(outputDirectory);

    const set<string> done = resume ? completedPairs(completedPath) : set<string>();
    if(resume)
        fprintf(stderr, "--resume: %zu pairs already complete.\n", done.size());
    FILE* lengthsFile = openOutput(lengthsPath, "fasta_x\tfasta_y\tlength\tdistinct_daw\toccurrences\n", resume, done);
    FILE* completedFile = openOutput(completedPath, "fasta_x\tfasta_y\n", resume, done);
    checkWrite(lengthsFile, lengthsPath);
    checkWrite(completedFile, completedPath);

    const size_t numberOfGenomes = genomes.size();
    const size_t totalComparisons = numberOfGenomes * (numberOfGenomes - 1) / 2;
    size_t comparisonNumber = 0;

    for(size_t indexX = 0; indexX + 1 < numberOfGenomes; indexX++){
        for(size_t indexY = indexX + 1; indexY < numberOfGenomes; indexY++){
            const Genome& genomeX = genomes[indexX];
            const Genome& genomeY = genomes[indexY];
            comparisonNumber++;

            if(done.count(genomeX.fileName + "\t" + genomeY.fileName)){
                fprintf(stderr, "[%zu/%zu] %s vs %s: already computed, skipped\n", comparisonNumber, totalComparisons,
                        genomeX.name.c_str(), genomeY.name.c_str());
                continue;
            }

            LengthStatistics lengthStatistics;
            computeLengthStatistics(genomeX.regions, genomeY.regions, lengthStatistics);

            // The rows per length first, then the row of the pair (which confirms it).
            Total distinctDaws = 0;
            for(const auto& entry : lengthStatistics){
                if(entry.second.distinctCount == 0)
                    continue;
                const Total length = entry.first;
                const Total distinct = entry.second.distinctCount;
                const Total occurrences = entry.second.occurrenceCount;
                fprintf(lengthsFile, "%s\t%s\t%llu\t%llu\t%llu\n", genomeX.fileName.c_str(), genomeY.fileName.c_str(),
                        length, distinct, occurrences);
                distinctDaws += distinct;
            }
            checkWrite(lengthsFile, lengthsPath);
            fprintf(completedFile, "%s\t%s\n", genomeX.fileName.c_str(), genomeY.fileName.c_str());
            checkWrite(completedFile, completedPath);

            fprintf(stderr, "[%zu/%zu] %s vs %s: %llu distinct DAWs\n", comparisonNumber, totalComparisons,
                    genomeX.name.c_str(), genomeY.name.c_str(), distinctDaws);
        }
    }
    if(fclose(lengthsFile) != 0 || fclose(completedFile) != 0)
        fail("Error while closing the TSV files (disk full?)");
    fprintf(stderr, "Done: %zu comparisons. Output in %s\n", totalComparisons, outputDirectory.string().c_str());
    return 0;
}

#ifndef DAWFASTALIB
int main(int argc, char** argv){
    installOutOfMemoryHandler();
    bool includeReverseComplement = false;
    bool resume = false;
    vector<string> positionalArguments;
    for(int argumentIndex = 1; argumentIndex < argc; argumentIndex++){
        const string argument = argv[argumentIndex];
        if(argument == "--rc")
            includeReverseComplement = true;
        else if(argument == "--resume")
            resume = true;
        else
            positionalArguments.push_back(argument);
    }
    if(positionalArguments.size() != 2)
        fail(string("Use: ") + argv[0] + " <dataset_directory> <output_directory> [--rc] [--resume]");
    return runFastaDataset(positionalArguments[0], filesystem::path(positionalArguments[1]), includeReverseComplement, resume);
}
#endif  // DAWFASTALIB
