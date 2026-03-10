#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

constexpr double electron_mass = 9.10938356e-31; // kg
constexpr double elementary_charge = 1.602176634e-19; // C
constexpr int mu = 1e6; // frequency_collision (Hz)
constexpr double tt = 1; //total time (s)
double vx = 0.0, vy = 0.0; //initial velocity
double eps; //energy in eV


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

    // for (int step = 0; step < N_STEPS; step++) {
    // // 1. generate r, compute dt
    // // 2. update vz with acceleration, compute eps
    // // 3. print eps (for now)
}
//}