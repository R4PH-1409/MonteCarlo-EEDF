#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <iomanip>
#include <filesystem>

constexpr double electron_mass = 9.10938356e-31; // kg
constexpr double elementary_charge = 1.602176634e-19; // C
constexpr double mu = 1e12; // frequency_collision (Hz)
constexpr double tt = 1; //total time (s)
double vx = 0.0, vy = 0.0; //initial velocity
double eps; //energy in eV
constexpr double N_GAS = 3.22e22;      // m^-3 (1 Torr, 300 K)

// Structure to store a single collision process
struct Process {
    std::string type;
    std::string name;
    double threshold = 0.0;
    std::vector<double> energy;
    std::vector<double> sigma;
};

// Remove \r from end of line (Windows line endings)
void strip_cr(std::string& line) {
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
}

// Reads an LXCat-formatted file and returns a list of collision processes
std::vector<Process> read_lxcat(const std::string& path) {

    std::vector<Process> processes;
    std::ifstream f(path);
    std::string line;

    // Returns true if the line is a recognised collision type
    auto is_type = [](const std::string& l) {
        return l == "ELASTIC" || l == "EFFECTIVE" ||
               l == "EXCITATION" || l == "IONIZATION";
    };

    Process current;
    bool inside_table   = false;
    bool has_process    = false;
    bool read_threshold = false;

    while (std::getline(f, line)) {
        strip_cr(line);

        // 1. Detect start of a new collision process
        if (is_type(line)) {
            if (has_process)
                processes.push_back(current);

            current         = Process();
            current.type    = line;
            has_process     = true;
            inside_table    = false;
            read_threshold  = false;
            continue;
        }

        if (!has_process) continue;

        // 2. First non-keyword line after the type = gas/state name
        if (current.name.empty() && line.substr(0,7) != "SPECIES"
                                 && line.substr(0,7) != "COMMENT"
                                 && line.substr(0,5) != "PARAM"
                                 && line.substr(0,3) != "---") {
            current.name = line;
            continue;
        }

        // 3. Read threshold energy (first numeric line before the data table)
        if (!inside_table && !read_threshold) {
            if (!line.empty() && (std::isdigit(line[0]) || line[0] == ' ')) {
                std::istringstream ss(line);
                ss >> current.threshold;
                read_threshold = true;
                continue;
            }
        }

        // 4. Lines of dashes mark the start and end of the data table
        if (line.substr(0, 3) == "---") {
            inside_table = !inside_table;
            continue;
        }

        // 5. Inside the table: read energy and cross-section pairs
        if (inside_table) {
            std::istringstream ss(line);
            double e, s;
            if (ss >> e >> s) {
                current.energy.push_back(e);
                current.sigma.push_back(s);
            }
        }
    }

    // Save the last process
    if (has_process)
        processes.push_back(current);

    return processes;
}

//Returns the cross/section (m2) for a given energy (eV)
//by linear interolation of the data table
double interpolate( const Process& p, double eps){
    if (eps < p.energy[0] || eps > p.energy.back())
        return 0.0;

    for(int i = 0; i < p.energy.size(); i++){
        if (eps < p.energy[i]){
            double e1 = p.energy[i-1];
            double e2 = p.energy[i];
            double s1 = p.sigma[i-1];
            double s2 = p.sigma[i];
            return s1 + (s2 - s1) * (eps - e1) / (e2 - e1);
        }
    }
    
    return 0.0;
}
// ── Table builder ─────────────────────────────────────────────────────────────
void build_table(const std::vector<Process>& processes,
                 double e_min, double e_max, int n_points,
                 const std::string& output_path) {

    std::ofstream f(output_path);

    // Header
    f << "# energy(eV)";
    for (const auto& p : processes)
        f << "\tsigma_" << p.name;
    for (const auto& p : processes)
        f << "\tP_" << p.name;
    for (int j = 0; j < (int)processes.size(); j++)
        f << "\tCDF_" << j;
    f << "\n";

    for (int i = 0; i < n_points; i++) {

        // Log grid
        double eps = e_min * std::pow(e_max / e_min, i / (n_points - 1.0));

        // Electron speed at this energy
        double v = std::sqrt(2.0 * eps * elementary_charge / electron_mass);

        // Cross sections and probabilities
        std::vector<double> sigma(processes.size());
        std::vector<double> P(processes.size());
        for (int j = 0; j < (int)processes.size(); j++) {
            sigma[j] = interpolate(processes[j], eps);
            P[j]     = N_GAS * sigma[j] * v / mu;
        }

        // CDF
        std::vector<double> cdf(processes.size());
        double cumulative = 0.0;
        for (int j = 0; j < (int)processes.size(); j++) {
            cumulative += P[j];
            cdf[j] = cumulative;
        }
        // Last entry should not exceed 1.0 (null collision fills the rest)
        if (cdf.back() > 1.0) {
            std::cerr << "WARNING: total probability > 1 at eps = " << eps
                      << " eV. Consider increasing MU.\n";
        }

        // Write to file
        f << std::scientific << std::setprecision(6) << eps;
        for (int j = 0; j < (int)processes.size(); j++)
            f << "\t" << sigma[j];
        for (int j = 0; j < (int)processes.size(); j++)
            f << "\t" << P[j];
        for (int j = 0; j < (int)processes.size(); j++)
            f << "\t" << cdf[j];
        f << "\n";
    }

    std::cout << "Table written to " << output_path << "\n";
}
int main() {
    auto processes = read_lxcat("CO2_LXCat.txt");

    std::cout << "Total processes found: " << processes.size() << "\n\n";

    for (const auto& p : processes) {
        std::cout << "Type:      " << p.type      << "\n"
                  << "Name:      " << p.name      << "\n"
                  << "Threshold: " << p.threshold << " eV\n"
                  << "Points:    " << p.energy.size() << "\n"
                  << "---\n";
    }

    // Only build the table if it doesn't exist yet
        std::string table_path = "/mnt/c/Users/rafae/OneDrive/Desktop/MEFT/1st Year/AdvncPhysics/Physics/lookup_table.txt";
        std::cout << "Looking for table at: " << table_path << "\n";
        std::cout << "Exists: " << std::filesystem::exists(table_path) << "\n";
        std::cout << "Current directory: " << std::filesystem::current_path() << "\n";
        
        if (!std::filesystem::exists(table_path)) {
            std::cout << "Lookup table not found. Building...\n";
            build_table(processes, 1e-3, 100.0, 10000, table_path);
        } else {
        std::cout << "Lookup table found. Skipping build.\n";
        }
}
//}