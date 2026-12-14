// main.cpp -- Entry point for Discriminative Absent Words (DAWs): interactive menu or command line options.
//
// The program can be driven in two ways, with the same three operations:
//   - NO ARGUMENTS: an interactive menu asks, one question at a time, the parameters of the chosen operation (a default is shown
//     in brackets and is used on an empty answer). The menu keeps running until 0 (Exit).
//   - WITH ARGUMENTS: the first argument chooses the operation, the others are its parameters. Nothing is asked, so it can be used
//     in scripts. The operation is run once and the program ends.
// Both ways end in the same functions (writeDawOperation, distancesOperation, fastaDatasetOperation).
//
// Every operation is a function of one of the three libraries:
//   1) write daw_set.txt and daw_m_set.txt (every DAW of two collections of words)   -> daw_set.cpp   (writeDawFiles)
//   2) compute delta(X,Y) and delta tilde(X,Y), or delta_k and delta tilde_k, of two collections of words
//                                                                                    -> daw_stats.cpp (computeDAWDistancesWithThreshold)
//   3) run on a dataset of FASTA files, writing pair_length_statistics.tsv           -> daw_fasta.cpp (runFastaDataset)
//
// Usage:    ./daw                                                   (no arguments: everything is asked at the prompt)
//           ./daw --files <X.txt> <Y.txt> [--out DIR]                   (operation 1; default output directory: .)
//           ./daw --distances <X.txt> <Y.txt> [--k N]                   (operation 2; default k: 1, i.e. delta and delta tilde)
//           ./daw --fasta <dataset_dir> [--out DIR] [--rc] [--resume] (operation 3; default output directory: daw_output)
//           ./daw --help
//   --files      two files X and Y, one word per row.
//   --distances  two files X and Y, one word per row; --k N keeps only the DAWs of length >= N (delta_k and delta tilde_k).
//   --fasta      a directory with one FASTA file per genome; --rc adds the reverse complement of every region;
//                --resume continues a previous run left in the output directory (same dataset and same --rc, not checked).
//                Without --resume the library refuses to overwrite the files of a previous run.
//   --out        output directory (only for --files and --fasta).
//   --help, -h   prints the usage and ends.
// The files and the dataset directory are positional (their order matters); --out, --k, --rc and --resume can be anywhere after
// the operation. With arguments nothing is asked: a wrong, missing or misplaced argument (for example --rc with --files) prints
// a message and ends the program with an error, so that a typo is never silently ignored.
//
// Compile:  gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           g++ -O3 -std=c++17 main.cpp libsais/libsais.o -o daw
//           (daw_set.cpp, daw_stats.cpp and daw_fasta.cpp must be in the same folder; the libsais sources in the folder libsais/)
// Compile for pairs with N >= 2^31 (64 bit indexes, libsais64):
//           gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
//           gcc -O3 -c libsais/libsais64.c -o libsais/libsais64.o
//           g++ -O3 -std=c++17 -DDAW64 main.cpp libsais/libsais64.o libsais/libsais.o -o daw64
//
// Input of operations 1 and 2: two text files, one word per row (empty rows are ignored), as in daw_set.cpp.
// Input of operation 3: a directory with one FASTA file (.fa, .fna, .fasta) per genome, as in daw_fasta.cpp.
//
// As in the libraries, an error (file that cannot be opened, disk full, ...) prints a message and ends the program.

#define DAWFASTALIB             // removes the main of daw_fasta.cpp: this file has the only main (daw_stats.cpp already
                                // removes the one of daw_set.cpp through DAWLIB).
#include "daw_fasta.cpp"        // daw_stats.cpp and daw_set.cpp: writeDawFiles, readWords, computeDAWDistancesWithThreshold, runFastaDataset
#include <cctype>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;

// =====================================================================
//  1. Error checking
// =====================================================================

// Reads an integer >= 1 (the k of delta_k) from a text. Returns false, leaving value untouched, if the text is not a positive
// integer that fits in Unsigned. Used by the prompt and by the command line.
static bool parsePositiveInteger(const string& text, Unsigned& value){
    const bool onlyDigits = !text.empty() && text.find_first_not_of("0123456789") == string::npos;
    if(!onlyDigits || text.size() > 18)                         // at most 18 digits: no overflow, even with 64 bit Unsigned.
        return false;
    const unsigned long long parsedValue = stoull(text);
    if(parsedValue < 1 || parsedValue > (unsigned long long)numeric_limits<Unsigned>::max())
        return false;
    value = Unsigned(parsedValue);
    return true;
}

// Removes the white space at both ends and a pair of matching quotes around the text: a path dragged into a terminal is often
// quoted, and the quotes are not part of the path.
static string trimWhitespaceAndQuotes(string text){
    const char* whitespaceSymbols = " \t\r\n";
    const size_t firstKeptPosition = text.find_first_not_of(whitespaceSymbols);
    if(firstKeptPosition == string::npos)
        return string();                                        // only white space.
    const size_t lastKeptPosition = text.find_last_not_of(whitespaceSymbols);
    text = text.substr(firstKeptPosition, lastKeptPosition - firstKeptPosition + 1);
    const bool isQuoted = text.size() >= 2 && (text.front() == '"' || text.front() == '\'') && text.back() == text.front();
    if(isQuoted)
        text = text.substr(1, text.size() - 2);
    return text;
}

// Shows the question and reads a whole row (getline: paths can contain spaces). An empty answer gives defaultAnswer; if there is
// no default, the question is repeated. If the input ends (Ctrl+D, closed pipe) the program stops: without this check the loop
// would repeat the question forever.
static string askLine(const string& question, const string& defaultAnswer = string()){
    while(true){
        cout << question;
        if(!defaultAnswer.empty())
            cout << " [" << defaultAnswer << "]";
        cout << ": " << flush;

        string rawAnswer;
        if(!getline(cin, rawAnswer)){
            cout << "\n";
            fail("Input closed: stopped.");
        }
        const string answer = trimWhitespaceAndQuotes(rawAnswer);
        if(!answer.empty())
            return answer;
        if(!defaultAnswer.empty())
            return defaultAnswer;
        cout << "An answer is needed.\n";
    }
}

// Yes/no question. Accepts y, yes, s, si (Italian "sì" without accent) and n, no; anything else repeats the question.
static bool askYesNo(const string& question, bool defaultIsYes){
    const string defaultText = defaultIsYes ? "y" : "n";
    while(true){
        string answer = askLine(question + " (y/n)", defaultText);
        for(char& symbol : answer)
            symbol = char(tolower((unsigned char)symbol));
        if(answer == "y" || answer == "yes" || answer == "s" || answer == "si")
            return true;
        if(answer == "n" || answer == "no")
            return false;
        cout << "Please answer y or n.\n";
    }
}

// Asks for an integer >= 1 (the k of delta_k). The default is used on an empty answer; anything that is not a positive
// integer that fits in Unsigned repeats the question.
static Unsigned askPositiveInteger(const string& question, Unsigned defaultValue){
    while(true){
        Unsigned value;
        if(parsePositiveInteger(askLine(question, to_string(defaultValue)), value))
            return value;
        cout << "Please enter an integer >= 1.\n";
    }
}

// =====================================================================
//  2. Operations execution
// =====================================================================

// Operation 1 (daw_set.cpp): the DAWs of two collections of words, one row per DAW (d, p, length).
static void writeDawOperation(const string& pathX, const string& pathY, const string& outputDirectory){
    error_code creationError;
    filesystem::create_directories(outputDirectory, creationError);
    if(creationError)
        fail("Cannot create the directory " + outputDirectory + ": " + creationError.message());

    writeDawFiles(pathX, pathY, outputDirectory);
    cout << "Written daw_m_set.txt (multiset D_M) and daw_set.txt (set D(X,Y)) in " << outputDirectory << "\n";
}

// Operation 2 (daw_stats.cpp): delta = sum over the distinct DAWs of 1/|w|^2, delta tilde = same sum over all the occurrences.
// With k > 1 only the DAWs of length >= k are summed (delta_k and delta tilde_k); k = 1 gives delta and delta tilde.
static void distancesOperation(const string& pathX, const string& pathY, Unsigned minimumLength){
    const Words wordsX = readWords(pathX.c_str());
    const Words wordsY = readWords(pathY.c_str());
    if(wordsX.empty() || wordsY.empty())
        fail("Empty input");

    double delta = 0.0;
    double deltaTilde = 0.0;
    computeDAWDistancesWithThreshold(wordsX, wordsY, minimumLength, delta, deltaTilde);

    // delta and delta tilde for k = 1, delta_k and delta tilde_k otherwise.
    const string suffix = minimumLength == 1 ? string() : "_" + to_string(minimumLength);
    cout << setprecision(15);                                   // enough digits to recognize the double exactly.
    cout << "delta" << suffix << "        = " << delta << "\n";
    cout << "delta tilde" << suffix << "  = " << deltaTilde << "\n";
}

// Operation 3 (daw_fasta.cpp): all the pairs of genomes of a dataset. The progress is written on the standard error.
// Without resume the library refuses to overwrite the files of a previous run.
static void fastaDatasetOperation(const string& datasetDirectory, const string& outputDirectory, bool includeReverseComplement, bool resume){
    const filesystem::path outputPath = outputDirectory;
    runFastaDataset(datasetDirectory, outputPath, includeReverseComplement, resume);

    // The distances of the dataset are computed afterwards by the separate program daw_distance_matrix (daw_distance_matrix.cpp),
    // which reads pair_length_statistics.tsv from the output directory and writes the distance matrices for the thresholds k it is given.
    // A path with spaces needs the quotes on the command line.
    const string statisticsPath = (outputPath / "pair_length_statistics.tsv").string();
    const string directoryForCommandLine = outputDirectory.find(' ') == string::npos ? outputDirectory : "\"" + outputDirectory + "\"";
    cout << "Written " << statisticsPath << "\n";
    cout << "Next step: run daw_distance_matrix " << directoryForCommandLine << " <k1> [k2 ...]   (e.g. daw_distance_matrix "
         << directoryForCommandLine << " 1 5 10)\n";
    cout << "            choose the distance with --distance delta|tilde|both (default: both)\n";
}

// =====================================================================
//  3. Interactive menu
// =====================================================================

static void askWriteDawFiles(){
    const string pathX = askLine("File of the words X (one word per row)");
    const string pathY = askLine("File of the words Y (one word per row)");
    const string outputDirectory = askLine("Output directory", ".");
    writeDawOperation(pathX, pathY, outputDirectory);
}

static void askDistances(){
    const string pathX = askLine("File of the words X (one word per row)");
    const string pathY = askLine("File of the words Y (one word per row)");
    const Unsigned minimumLength = askPositiveInteger("Minimum length k of the DAWs (1 = all the DAWs)", 1);
    distancesOperation(pathX, pathY, minimumLength);
}

static void askFastaDataset(){
    const string datasetDirectory = askLine("Dataset directory (one FASTA file per genome)");
    const string outputDirectory = askLine("Output directory", "daw_output");
    const bool includeReverseComplement = askYesNo("Add the reverse complement of every region (--rc)?", false);

    // --resume only makes sense if the output directory already has the files of a previous run: the question is asked only
    // in that case. Without --resume, the library refuses to overwrite existing files, so a "no" ends the option without
    // touching anything.
    const filesystem::path outputPath = outputDirectory;
    const bool previousRunExists = filesystem::exists(outputPath / "completed_pairs.tsv") ||
                                   filesystem::exists(outputPath / "pair_length_statistics.tsv");
    bool resume = false;
    if(previousRunExists){
        cout << "Output files of a previous run found in " << outputDirectory << ".\n";
        cout << "Resuming needs the same dataset and the same answer about the reverse complement of that run (not checked).\n";
        resume = askYesNo("Resume the previous run (--resume)?", true);
        if(!resume){
            cout << "Nothing done: move or delete the old files, or choose another output directory.\n";
            return;
        }
    }

    fastaDatasetOperation(datasetDirectory, outputDirectory, includeReverseComplement, resume);
}

static int runInteractiveMenu(){
    while(true){
        cout << "\n=== Discriminative Absent Words ===\n"
             << "  1) Write daw_set.txt and daw_m_set.txt (the DAWs of two collections of words)\n"
             << "  2) Compute delta and delta tilde of two collections of words\n"
             << "  3) Run on a dataset of FASTA files (pair_length_statistics.tsv)\n"
             << "  0) Exit\n";
        const string choice = askLine("Choose an option");
        if(choice == "1")
            askWriteDawFiles();
        else if(choice == "2")
            askDistances();
        else if(choice == "3")
            askFastaDataset();
        else if(choice == "0")
            return 0;
        else
            cout << "Unknown option: " << choice << "\n";
    }
}

// =====================================================================
//  4. Command line, execution by parameters
// =====================================================================

static void printUsage(){
    cout << "Usage:\n"
         << "  daw                                                     interactive menu\n"
         << "  daw --files X.txt Y.txt [--out DIR]                     write daw_set.txt and daw_m_set.txt (default DIR: .)\n"
         << "  daw --distances X.txt Y.txt [--k N]                     delta and delta tilde (delta_k and delta tilde_k with --k; default k: 1)\n"
         << "  daw --fasta DATASET_DIR [--out DIR] [--rc] [--resume]   dataset of FASTA files (default DIR: daw_output)\n"
         << "  daw --help\n";
}

// The first argument chooses the operation, the others are its parameters. The files and the directory are positional
// (their order is the order on the command line); --out, --k, --rc and --resume can be anywhere after the operation.
// An option that does not belong to the chosen operation is an error, so that a typo is not silently ignored.
static int runCommandLine(const vector<string>& arguments){
    const string operation = arguments[0];
    if(operation == "--help" || operation == "-h"){
        printUsage();
        return 0;
    }
    if(operation != "--files" && operation != "--distances" && operation != "--fasta"){
        cerr << "Unknown operation: " << operation << "\n";
        printUsage();
        return 1;
    }

    vector<string> positionalArguments;                         // files of X and Y, or the dataset directory.
    string outputDirectory;                                     // empty: the default of the operation.
    Unsigned minimumLength = 1;                                 // k = 1 (all the DAWs) when --k is not given.
    bool includeReverseComplement = false;
    bool resume = false;
    for(size_t argumentIndex = 1; argumentIndex < arguments.size(); argumentIndex++){
        const string& argument = arguments[argumentIndex];
        if(argument == "--out"){
            if(operation == "--distances")
                fail("--out is not used by --distances");
            const bool hasNextArgument = argumentIndex + 1 < arguments.size();
            if(!hasNextArgument || arguments[argumentIndex + 1].rfind("--", 0) == 0)   // "--out --rc" is a missing directory.
                fail("--out needs a directory");
            outputDirectory = arguments[++argumentIndex];
        }else if(argument == "--k"){
            if(operation != "--distances")
                fail("--k is only used by --distances");
            if(++argumentIndex >= arguments.size() || !parsePositiveInteger(arguments[argumentIndex], minimumLength))
                fail("--k needs an integer >= 1");
        }else if(argument == "--rc"){
            if(operation != "--fasta")
                fail("--rc is only used by --fasta");
            includeReverseComplement = true;
        }else if(argument == "--resume"){
            if(operation != "--fasta")
                fail("--resume is only used by --fasta");
            resume = true;
        }else if(argument.rfind("--", 0) == 0){
            fail("Unknown option: " + argument);
        }else{
            positionalArguments.push_back(argument);
        }
    }

    if(operation == "--files"){
        if(positionalArguments.size() != 2)
            fail("--files needs two files: X.txt Y.txt");
        writeDawOperation(positionalArguments[0], positionalArguments[1], outputDirectory.empty() ? "." : outputDirectory);
    }else if(operation == "--distances"){
        if(positionalArguments.size() != 2)
            fail("--distances needs two files: X.txt Y.txt");
        distancesOperation(positionalArguments[0], positionalArguments[1], minimumLength);
    }else{
        if(positionalArguments.size() != 1)
            fail("--fasta needs one dataset directory");
        fastaDatasetOperation(positionalArguments[0], outputDirectory.empty() ? "daw_output" : outputDirectory,
                              includeReverseComplement, resume);
    }
    return 0;
}

// =====================================================================
//  5. Main
// =====================================================================

int main(int argc, char** argv){
    installOutOfMemoryHandler();
    if(argc > 1)
        return runCommandLine(vector<string>(argv + 1, argv + argc));
    return runInteractiveMenu();
}
