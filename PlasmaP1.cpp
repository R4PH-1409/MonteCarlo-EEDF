#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <iomanip>
#include <filesystem>
#include <chrono>

constexpr double electron_mass = 9.10938356e-31; // kg
constexpr double elementary_charge = 1.602176634e-19; // C

constexpr double KB   = 1.381e-23;  // Boltzmann constant (J/K)
constexpr double P    = 133.0;      // pressure (Pa) = 1 Torr
constexpr double T    = 300.0;      // gas temperature (K)
const double N_GAS    = P / (KB * T); // number density (m^-3)

// Structure to store a single collision process
struct Process {
    std::string type;
    std::string name;
    double threshold   = 0.0;
    double mass_ratio  = 0.0;  // m_e / M_gas, read from PARAM line (EFFECTIVE only)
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

        // 3. Parse PARAM line — extract m/M for EFFECTIVE processes
        if (line.substr(0, 5) == "PARAM") {
            // Format: "PARAM.:  m/M = 1.246770e-5, ..."
            auto pos = line.find("m/M =");
            if (pos != std::string::npos) {
                std::istringstream ss(line.substr(pos + 5));
                ss >> current.mass_ratio;
            }
            continue;
        }

        // 4. Read threshold energy (first numeric line before the data table)
        if (!inside_table && !read_threshold) {
            if (!line.empty() && (std::isdigit(line[0]) || line[0] == ' ')) {
                std::istringstream ss(line);
                ss >> current.threshold;
                read_threshold = true;
                continue;
            }
        }

        // 5. Lines of dashes mark the start and end of the data table
        if (line.substr(0, 3) == "---") {
            inside_table = !inside_table;
            continue;
        }

        // 6. Inside the table: read energy and cross-section pairs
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

// Extract base name: "CO2_LXCat.txt" → "CO2"
std::string get_gas_name(const std::string& lxcat_path) {
    // Get filename without directory
    size_t slash = lxcat_path.find_last_of("/\\");
    std::string filename = (slash == std::string::npos) ? 
                            lxcat_path : lxcat_path.substr(slash + 1);
    
    // Remove "_LXCat.txt" suffix
    size_t pos = filename.find("_LXCat");
    if (pos != std::string::npos)
        return filename.substr(0, pos);
    
    // Fallback: remove just the extension
    pos = filename.find_last_of('.');
    return (pos != std::string::npos) ? filename.substr(0, pos) : filename;
}

//Returns the cross/section (m2) for a given energy (eV)
//by linear interolation of the data table
double interpolate( const Process& p, double eps){
    if (eps < p.energy[0])
        return p.sigma[0];
    if (eps > p.energy.back())
        return p.sigma.back();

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
                 const std::string& output_path, double nu) {

    // Verify nu is large enough before building
    std::cout << "Verifying the collision frequency...\n";
    int n_check = 1000000;
    for (int i = 0; i < n_check; i++) {
        double eps = e_min + (e_max - e_min) * i / (n_check - 1.0);
        if (eps <= 0.0) continue;
        double v = std::sqrt(2.0 * eps * elementary_charge / electron_mass);
        double nu_total = 0.0;
        for (const auto& p : processes)
            nu_total += N_GAS * interpolate(p, eps) * v;
        if (nu_total > nu) {
            std::cerr << "ERROR: nu too small at eps = " << eps
                      << " eV (nu_total = " << nu_total
                      << " > nu = " << nu << "). Aborting table build.\n";
            return;
        }
    }
    std::cout << "nu verified. Building table...\n";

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
            P[j]     = N_GAS * sigma[j] * v / nu;
        }
        // CDF
        std::vector<double> cdf(processes.size());
        double cumulative = 0.0;
        for (int j = 0; j < (int)processes.size(); j++) {
            cumulative += P[j];
            cdf[j] = cumulative;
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

double compute_nu_min(const std::vector<Process>& processes) {

    double nu_max = 0.0;

    // Instead of a grid, use the actual energy points from all processes
    for (const auto& p : processes) {
        for (double eps : p.energy) {
            if (eps <= 0.0) continue;

            double v = std::sqrt(2.0 * eps * elementary_charge / electron_mass);

            // Sum contributions from ALL processes at this energy
            double nu_total = 0.0;
            for (const auto& p2 : processes)
                nu_total += N_GAS * interpolate(p2, eps) * v;

            nu_max = std::max(nu_max, nu_total);
        }
    }

    return nu_max;
}

// ── Table loader ─────────────────────────────────────────────────────────────
// Reads the lookup table into memory for use in the simulation    
struct LookUpTable {
    std::vector<double> energy; //energy grid (eV)
    std::vector<std::vector<double>> sigma; //sigma[j][i] = cross section for process j at energy i
    std::vector<std::vector<double>> cdf; //cdf[j][i] = cumulative probability for process j at energy i
    std::vector<double> nu_local; // nu_local[i] = max nu_total for eps >= energy[i]
    int n_processes;
    int n_points;
};

LookUpTable load_table(const std::string& path, int n_processes) {
    LookUpTable table;
    table.n_processes = n_processes;
    std::ifstream f(path);
    std::string line;

    // Skip header
    std::getline(f, line);

    //Initialise the inner vectors
    table.sigma.resize(n_processes);
    table.cdf.resize(n_processes);

    while (std::getline(f,line)) {
        std::istringstream ss(line);
        double val;

        //First column = energy
        ss >> val;
        table.energy.push_back(val);

        //Read n_processes sigma values
        for (int j = 0; j < n_processes; j++) {
            ss >> val;
            table.sigma[j].push_back(val);
        }

        //Read n_processes Probability values (not used in this example, but could be stored if needed)
        for (int j = 0; j < n_processes; j++) {
            ss >> val; // skip probability
        }

        //Read n_processes CDF values
        for (int j = 0; j < n_processes; j++) {
            ss >> val;
            table.cdf[j].push_back(val);
        }
    }
    
    table.n_points = table.energy.size();
    return table;
}

//Elastic collision - small energy loss, isotropic scattering in 3D (spherical coords)
void collision_elastic(double& vx, double& vy, double& vz, double mass_ratio, std::mt19937& rng) {
    //Compute the energy of the electron before the collision
    double eps = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz);

    //Apply small energy loss due to the mass ratio me << mi
    double Eps = eps * (1.0 - 2.0 * mass_ratio);
    if (Eps < 0.0) Eps = 0.0;

    //Computing new velocity magnitude after the collision
    double V = std::sqrt(2.0 * Eps / electron_mass);

    //Isotropic scattering: uniform over unit sphere
    std::uniform_real_distribution<double> uni01(0.0, 1.0);
    double cos_theta = 1.0 - 2.0 * uni01(rng);   // polar angle: uniform in cos θ
    double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
    double phi       = 2.0 * M_PI * uni01(rng);   // azimuthal angle

    vx = V * sin_theta * std::cos(phi);
    vy = V * sin_theta * std::sin(phi);
    vz = V * cos_theta;
}

//Inelastic collision - fixed energy loss, isotropic scattering in 3D (spherical coords)
void collision_inelastic(double& vx, double& vy, double& vz, double threshold, std::mt19937& rng) {
    //Compute the current energy
    double eps = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz);

    //Apply energy loss: eps' = eps - threshold
    double Eps = eps - threshold * elementary_charge; //convert threshold from eV to J

    //Energy cannot be negative — zero out velocity and exit
    if (Eps < 0.0) {
        vx = 0.0;
        vy = 0.0;
        vz = 0.0;
        return;
    }

    //Computing new velocity magnitude after the collision
    double V = std::sqrt(2.0 * Eps / electron_mass);

    //Isotropic scattering: uniform over unit sphere
    std::uniform_real_distribution<double> uni01(0.0, 1.0);
    double cos_theta = 1.0 - 2.0 * uni01(rng);   // polar angle: uniform in cos θ
    double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
    double phi       = 2.0 * M_PI * uni01(rng);   // azimuthal angle

    vx = V * sin_theta * std::cos(phi);
    vy = V * sin_theta * std::sin(phi);
    vz = V * cos_theta;
}


int main(int argc, char* argv[]) {

    // Default values
    std::string lxcat_file = "";
    double EN = 100.0;

    // Read arguments
    if (argc > 1) lxcat_file = argv[1];
    if (argc > 2) EN = std::atof(argv[2]);

    // Check if gas file was provided
    if (lxcat_file.empty()) {
        std::cerr << "ERROR: No LXCat file provided.\n";
        std::cerr << "Usage: ./sim <LXCat_file> <E/N in Td>\n";
        std::cerr << "Example: ./sim CO2_LXCat.txt 100\n";
        return 1;
    }

    std::cout << "Gas file: " << lxcat_file << "\n";
    std::cout << "E/N:      " << EN         << " Td\n";

    // Initial conditions
    int N_electrons = 1000;
    int N_Collisions  = 100'000'000;
    int N_Col_per_electron = N_Collisions / N_electrons;
    
    double E_Field = EN * 1e-21 * N_GAS;
    double ax    = (elementary_charge / electron_mass) * E_Field;

    // Random number generator
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    // Start clock
    auto start = std::chrono::high_resolution_clock::now();

    // Read collision processes
    auto processes = read_lxcat(lxcat_file);
    if (processes.empty()) {
        std::cerr << "ERROR: No processes found in file.\n";
        return 1;
    }

    double nu = 1.5 * compute_nu_min(processes);
    std::cout << "Using nu = " << nu << "\n";

    // Derive table path from gas name
    std::string gas_name   = get_gas_name(lxcat_file);
    std::string table_path = gas_name + "_lookup_table.txt";

    std::cout << "Gas:        " << gas_name   << "\n";
    std::cout << "Table path: " << table_path << "\n";
    std::cout << "Exists:     " << std::filesystem::exists(table_path) << "\n";

    if (!std::filesystem::exists(table_path)) {
        std::cout << "Lookup table not found. Building...\n";
        build_table(processes, 1e-3, 30.0, 10000, table_path, nu);
    } else {
        std::cout << "Lookup table found. Skipping build.\n";
    }

    // Load the lookup table into memory
    auto table = load_table(table_path, processes.size());
    if (table.n_points == 0) {
        std::cerr << "ERROR: Lookup table is empty.\n";
        return 1;
    }

    // Vector to storage the count of each process
    std::vector<int> collision_count(processes.size(), 0);
    int null_count = 0;

    // EEDF Calc    
    int n_bins = 200;
    double eps_max_hist = 35.0; //eV
    double d_eps = eps_max_hist / n_bins; 
    
    // 2D histogram — one per electron
    std::vector<std::vector<double>> hist_all(N_electrons, std::vector<double>(n_bins, 0.0));

    // Swarm Parameters
    double sum_vx   = 0.0;  // for drift velocity
    double sum_eps  = 0.0;  // for mean energy
    double total_time = 0.0;
    long long swarm_steps = 0; // post-burn-in step count for averaging
    int n_ion = 0;

    // Simulation loop over electrons
    for (int e = 0; e < N_electrons; e++) {
        std::normal_distribution<double> thermal(0.0, std::sqrt(KB * T / electron_mass));

        double vx = thermal(rng);
        double vy = thermal(rng);
        double vz = thermal(rng);
        
        int N_burnin = N_Col_per_electron * 0.65; // % de burn-in

        for (int step = 0; step < N_Col_per_electron + N_burnin; step++) {
            // 1. Sample free flight time
            double r1;
            do {
                r1 = uni(rng);
            } while (r1 == 0.0 || r1 == 1.0);

            double dt = -std::log(r1) / nu;

            // 2. Update velocity and compute energy
            vx += ax * dt;
            double eps = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz) / elementary_charge;

            // 3. Sample EEDF and swarm quantities HERE — pre-collision, free-flight energy.
            //    This must happen at every step (including null collisions) so the distribution
            //    represents the time-averaged energy during free flight, not biased by collision events.
            if (step >= N_burnin) {
                sum_vx     += vx;
                sum_eps    += eps;
                total_time += dt;
                swarm_steps++;
                if (eps >= 0.0 && eps < eps_max_hist) {
                    int bin = int(eps / d_eps);
                    hist_all[e][bin]++;
                }
            }

            // 4. Clamp energy to table range for lookup
            double eps_clamped = eps;
            if (eps_clamped < table.energy.front()) eps_clamped = table.energy.front();
            if (eps_clamped > table.energy.back())  eps_clamped = table.energy.back();

            // 5. Direct log-indexing
            int idx = (int)(std::log(eps_clamped / table.energy.front()) / std::log(table.energy.back() / table.energy.front()) * (table.n_points - 1));
            idx = std::max(0, std::min(idx, table.n_points - 1));

            // 6. Decide if real or null collision
            double r2 = uni(rng);

            // total real-collision probability
            double real_prob = table.cdf[table.n_processes - 1][idx];

            if (r2 > real_prob) {
                // null collision — no physics change
                null_count++;
                continue;
            }

            // 7. Select REAL collision type
            int collision = -1;
            for (int j = 0; j < table.n_processes; j++) {
                if (r2 < table.cdf[j][idx]) {
                    collision = j;
                    break;
                }
            }

            // Safety check
            if (collision == -1) {
                null_count++;
                continue;
            }

            // 8. Apply collision physics
            if (processes[collision].type == "EFFECTIVE") {
                // Elastic collision — use m/M ratio parsed from LXCat PARAM line
                if (processes[collision].mass_ratio <= 0.0) {
                    std::cerr << "WARNING: mass_ratio not set for process '"
                              << processes[collision].name
                              << "'. Skipping elastic collision.\n";
                } else {
                    collision_elastic(vx, vy, vz, processes[collision].mass_ratio, rng);
                }

            } else if (processes[collision].type == "IONIZATION") {
                // Ionization — energy shared between primary and secondary electrons
                double eps_J = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz);
                double threshold_J = processes[collision].threshold * elementary_charge;

                double eps_after = (eps_J - threshold_J) / 2.0;
                if (eps_after < 0) eps_after = 0;

                double V = std::sqrt(2.0 * eps_after / electron_mass);

                // Isotropic scattering in 3D
                std::uniform_real_distribution<double> uni01(0.0, 1.0);
                double cos_theta = 1.0 - 2.0 * uni01(rng);
                double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
                double phi       = 2.0 * M_PI * uni01(rng);

                vx = V * sin_theta * std::cos(phi);
                vy = V * sin_theta * std::sin(phi);
                vz = V * cos_theta;

            } else {
                // Excitation — inelastic collision with threshold energy loss
                collision_inelastic(vx, vy, vz, processes[collision].threshold, rng);
            }

            // Update collision counters
            collision_count[collision]++;
            if (processes[collision].type == "IONIZATION") n_ion++;
        } // end of step loop
    } // end of electron loop

    // Average EEDF across electrons
    std::vector<double> hist_avg(n_bins, 0.0);
    std::vector<double> hist_std(n_bins, 0.0);

    for (int i = 0; i < n_bins; i++) {
        for (int e = 0; e < N_electrons; e++)
            hist_avg[i] += hist_all[e][i];
        hist_avg[i] /= N_electrons;
        
        // Standard deviation
        for (int e = 0; e < N_electrons; e++)
            hist_std[i] += std::pow(hist_all[e][i] - hist_avg[i], 2);
        hist_std[i] = std::sqrt(hist_std[i] / N_electrons);
    }

    std::cout << "Null: " << null_count << "\n";
    for (int j = 0; j < (int)processes.size(); j++)
        std::cout << "Process " << j << " (" << processes[j].name << "): " << collision_count[j] << "\n";
        
    // Normalise hist_avg
    double sum = 0.0;
    for (int i = 0; i < n_bins; i++)
        sum += hist_avg[i];

    std::ofstream eedf_file("eedf.txt");
    eedf_file << "# eps_mid(eV)  f_avg(eps)  f_std(eps)\n";

    for (int i = 0; i < n_bins; i++) {
        double eps_mid = (i + 0.5) * d_eps;
        double f_avg   = hist_avg[i] / (sum * d_eps);
        double f_std   = hist_std[i] / (sum * d_eps);
        eedf_file << eps_mid << "\t" << f_avg << "\t" << f_std << "\n";
    }
    std::cout << "EEDF written to eedf.txt\n";

    // Swarm parameters output
    double vd       = (swarm_steps > 0) ? sum_vx  / swarm_steps : 0.0;
    double mean_eps = (swarm_steps > 0) ? sum_eps / swarm_steps : 0.0;
    double alpha_N  = (vd > 0) ? n_ion / (total_time * vd * N_GAS) : 0.0;

    std::cout << "\n── Swarm Parameters ──────────────────\n";
    std::cout << "Drift velocity:      " << vd       << " m/s\n";
    std::cout << "Mean energy:         " << mean_eps << " eV\n";
    std::cout << "Ionisation coeff:    " << alpha_N  << " m^2\n";
    std::cout << "Total time:          " << total_time << " s\n";

    // Stop clock
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;
    std::cout << "Simulation time: " << elapsed.count() << " s\n";

    return 0;
}