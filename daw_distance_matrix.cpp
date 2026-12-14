// daw_distance_matrix.cpp -- distance matrices delta_k and delta tilde_k from the output of daw_fasta.cpp (or option 3 of
// main.cpp) on a dataset of FASTA files: pair_length_statistics.tsv, with the counters of every pair of genomes and DAW length:
//     delta_k(X,Y)       = sum over the lengths l >= k of distinct_daw(X,Y,l) / l^2
//     delta tilde_k(X,Y) = sum over the lengths l >= k of occurrences(X,Y,l) / l^2
// The counters do not depend on k: the same file gives the matrices of any k, with no recomputation of DAWs.
// This program is independent of the DAW program: it only reads its TSV files, and it is run afterwards, as many times as
// needed, choosing each time the thresholds k and the distance.
//
// Usage:    ./daw_distance_matrix <statistics_directory> <k1> [k2 k3 ...] [--distance delta|tilde|both]
//   statistics_directory  the folder with pair_length_statistics.tsv and completed_pairs.tsv.
//   k1 k2 ...             thresholds, integers >= 1 (k = 1: all the DAWs, i.e. delta and delta tilde).
//   --distance            which matrices to write: delta (distinct DAWs), tilde (all the occurrences) or both (default).
// Compile:  g++ -O3 -std=c++17 daw_distance_matrix.cpp -o daw_distance_matrix
// Output:   in the CURRENT directory, for every k: deltaK/delta_k<k>.phy and/or tildeK/tilde_k<k>.phy (PHYLIP format: number of
//           genomes on line 1, then one row per genome: name and distances separated by tabs, 17 significant digits). Genomes in
//           alphabetical order, diagonal 0.
//
// The genomes of the matrices are those of completed_pairs.tsv (which has a row for every pair, also for the pairs without
// DAWs, which have no row in pair_length_statistics.tsv). The input is assumed correct and complete.

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
namespace fs = std::filesystem;

using Matrix = vector<vector<double> >;

// A row of pair_length_statistics.tsv: the counters of the DAWs of one length for one pair of genomes.
struct StatisticsRow {
    string genomeX;
    string genomeY;
    long long length;
    double distinctDaws;
    double occurrences;
};

// =====================================================================
//  1. Reading of the TSV files
// =====================================================================

// Splits a row at the tabs. A '\r' at the end of the row (file written on Windows) is removed.
static vector<string> splitTabs(const string& line){
    vector<string> fields;
    string field;
    stringstream lineStream(line);
    while(getline(lineStream, field, '\t'))
        fields.push_back(field);
    if(!fields.empty() && !fields.back().empty() && fields.back().back() == '\r')
        fields.back().pop_back();
    return fields;
}

// Position of the column called columnName in the header row.
static int findColumn(const vector<string>& header, const string& columnName){
    for(size_t columnIndex = 0; columnIndex < header.size(); columnIndex++)
        if(header[columnIndex] == columnName)
            return int(columnIndex);
    throw runtime_error("Column '" + columnName + "' not found");
}

// "Cow.fasta" -> "Cow": the name of the genome in the matrices.
static string genomeName(const string& fastaFile){
    return fs::path(fastaFile).stem().string();
}

// All the rows of pair_length_statistics.tsv.
static vector<StatisticsRow> readStatistics(const string& path){
    ifstream file(path);
    if(!file)
        throw runtime_error("Cannot open " + path);
    string line;
    getline(file, line);                                        // header.
    const vector<string> header = splitTabs(line);
    const int columnOfX = findColumn(header, "fasta_x");
    const int columnOfY = findColumn(header, "fasta_y");
    const int columnOfLength = findColumn(header, "length");
    const int columnOfDistinct = findColumn(header, "distinct_daw");
    const int columnOfOccurrences = findColumn(header, "occurrences");
    const int highestColumn = max(max(columnOfX, columnOfY), max(columnOfLength, max(columnOfDistinct, columnOfOccurrences)));

    vector<StatisticsRow> rows;
    while(getline(file, line)){
        const vector<string> fields = splitTabs(line);
        if(fields.size() <= size_t(highestColumn))
            continue;                                           // blank row.
        StatisticsRow row;
        try{
            row.length = stoll(fields[columnOfLength]);
            row.distinctDaws = stod(fields[columnOfDistinct]);
            row.occurrences = stod(fields[columnOfOccurrences]);
        }catch(const exception&){
            throw runtime_error("Invalid number in " + path);
        }
        row.genomeX = genomeName(fields[columnOfX]);
        row.genomeY = genomeName(fields[columnOfY]);
        rows.push_back(row);
    }
    return rows;
}

// The names of all the genomes of completed_pairs.tsv, in alphabetical order.
static vector<string> readGenomeNames(const string& path){
    ifstream file(path);
    if(!file)
        throw runtime_error("Cannot open " + path);
    string line;
    getline(file, line);                                        // header.
    const vector<string> header = splitTabs(line);
    const int columnOfX = findColumn(header, "fasta_x");
    const int columnOfY = findColumn(header, "fasta_y");

    set<string> uniqueNames;                                    // a set keeps them sorted.
    while(getline(file, line)){
        const vector<string> fields = splitTabs(line);
        if(fields.size() <= size_t(max(columnOfX, columnOfY)))
            continue;
        uniqueNames.insert(genomeName(fields[columnOfX]));
        uniqueNames.insert(genomeName(fields[columnOfY]));
    }
    return vector<string>(uniqueNames.begin(), uniqueNames.end());
}

// =====================================================================
//  2. Output
// =====================================================================

// PHYLIP matrix: the number of genomes, then one row per genome (name, then the distances separated by tabs).
static void savePhylipMatrix(const fs::path& path, const vector<string>& genomeNames, const Matrix& matrix){
    ofstream output(path);
    if(!output)
        throw runtime_error("Cannot create " + path.string());
    output << genomeNames.size() << "\n" << setprecision(17);
    for(size_t row = 0; row < genomeNames.size(); row++){
        output << genomeNames[row];
        for(size_t column = 0; column < genomeNames.size(); column++)
            output << '\t' << matrix[row][column];
        output << "\n";
    }
}

// =====================================================================
//  3. Main
// =====================================================================

int main(int argc, char** argv){
    const string usage = "<statistics_directory> <k1> [k2 k3 ...] [--distance delta|tilde|both]";
    if(argc < 3){
        cerr << "Use: " << argv[0] << " " << usage << "\n";
        return 1;
    }
    try{
        const fs::path statisticsDirectory = argv[1];

        // The arguments after the directory: the thresholds k (integers >= 1: stoll alone would accept "5abc" and negative
        // numbers) and, anywhere among them, --distance followed by delta, tilde or both.
        vector<long long> thresholds;
        string distance = "both";
        for(int argumentIndex = 2; argumentIndex < argc; argumentIndex++){
            const string argument = argv[argumentIndex];
            if(argument == "--distance"){
                if(argumentIndex + 1 >= argc)
                    throw runtime_error("--distance needs one of: delta, tilde, both");
                distance = argv[++argumentIndex];
                if(distance != "delta" && distance != "tilde" && distance != "both")
                    throw runtime_error("--distance must be delta, tilde or both, not '" + distance + "'");
                continue;
            }
            const bool onlyDigits = !argument.empty() && argument.size() <= 18 &&
                                    argument.find_first_not_of("0123456789") == string::npos;
            if(!onlyDigits || stoll(argument) < 1)
                throw runtime_error("k must be an integer >= 1, not '" + argument + "'");
            thresholds.push_back(stoll(argument));
        }
        if(thresholds.empty())
            throw runtime_error("no threshold k given. Use: " + usage);

        const vector<string> genomeNames = readGenomeNames((statisticsDirectory / "completed_pairs.tsv").string());
        const vector<StatisticsRow> rows = readStatistics((statisticsDirectory / "pair_length_statistics.tsv").string());

        map<string, int> indexOfGenome;                         // position of every genome in the matrices.
        for(size_t genomeIndex = 0; genomeIndex < genomeNames.size(); genomeIndex++)
            indexOfGenome[genomeNames[genomeIndex]] = int(genomeIndex);
        const size_t numberOfGenomes = genomeNames.size();

        // One pair of matrices for every k. Every row adds its term, in both symmetric cells, to the matrices whose k <= length.
        vector<Matrix> deltaMatrices(thresholds.size(), Matrix(numberOfGenomes, vector<double>(numberOfGenomes, 0.0)));
        vector<Matrix> deltaTildeMatrices(thresholds.size(), Matrix(numberOfGenomes, vector<double>(numberOfGenomes, 0.0)));
        for(size_t rowIndex = 0; rowIndex < rows.size(); rowIndex++){
            const StatisticsRow& row = rows[rowIndex];
            const int indexX = indexOfGenome[row.genomeX];
            const int indexY = indexOfGenome[row.genomeY];
            const double lengthAsDouble = double(row.length);
            const double deltaTerm = row.distinctDaws / (lengthAsDouble * lengthAsDouble);
            const double deltaTildeTerm = row.occurrences / (lengthAsDouble * lengthAsDouble);
            for(size_t thresholdIndex = 0; thresholdIndex < thresholds.size(); thresholdIndex++){
                if(row.length < thresholds[thresholdIndex])
                    continue;
                deltaMatrices[thresholdIndex][indexX][indexY] += deltaTerm;
                deltaMatrices[thresholdIndex][indexY][indexX] += deltaTerm;
                deltaTildeMatrices[thresholdIndex][indexX][indexY] += deltaTildeTerm;
                deltaTildeMatrices[thresholdIndex][indexY][indexX] += deltaTildeTerm;
            }
        }

        const bool writeDelta = distance != "tilde";
        const bool writeDeltaTilde = distance != "delta";
        if(writeDelta)
            fs::create_directories("deltaK");
        if(writeDeltaTilde)
            fs::create_directories("tildeK");
        for(size_t thresholdIndex = 0; thresholdIndex < thresholds.size(); thresholdIndex++){
            const string thresholdText = to_string(thresholds[thresholdIndex]);
            cout << "k = " << thresholdText << ": written";
            if(writeDelta){
                savePhylipMatrix(fs::path("deltaK") / ("delta_k" + thresholdText + ".phy"), genomeNames, deltaMatrices[thresholdIndex]);
                cout << " deltaK/delta_k" << thresholdText << ".phy";
            }
            if(writeDeltaTilde){
                savePhylipMatrix(fs::path("tildeK") / ("tilde_k" + thresholdText + ".phy"), genomeNames, deltaTildeMatrices[thresholdIndex]);
                cout << (writeDelta ? " and" : "") << " tildeK/tilde_k" << thresholdText << ".phy";
            }
            cout << "\n";
        }
    }catch(const exception& error){
        cerr << "Error: " << error.what() << "\n";
        return 1;
    }
    return 0;
}
