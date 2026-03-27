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
const double nu = 5e10; // frequency_collision (Hz)
constexpr double tt = 1; //total time (s)
constexpr double KB   = 1.381e-23;  // Boltzmann constant (J/K)
constexpr double P    = 133.0;      // pressure (Pa) = 1 Torr
constexpr double T    = 300.0;      // gas temperature (K)
const double N_GAS    = P / (KB * T); // number density (m^-3)

int N_Steps = 1000000; // 1 milhão de steps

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
//Elastic collision
void collision_elastic(double& vx, double& vy, double& vz,
                       double mass_ratio, std::mt19937& rng) {

    double v2  = vx*vx + vy*vy + vz*vz;
    double v   = std::sqrt(v2);

    // Scattering angles
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    double cos_chi = 1.0 - 2.0 * uni(rng);   // isotropic scattering
    double sin_chi = std::sqrt(1.0 - cos_chi*cos_chi);
    double eta     = 2.0 * M_PI * uni(rng);   // azimuthal angle

    // Energy loss (elastic)
    double v_new = std::sqrt(v2 * (1.0 - 2.0 * mass_ratio * (1.0 - cos_chi)));

    // Polar angles of velocity before collision
    double cos_theta = vz / v;
    double sin_theta = std::sqrt(vx*vx + vy*vy) / v;
    double cos_phi   = (sin_theta > 1e-10) ? vx / (v * sin_theta) : 1.0;
    double sin_phi   = (sin_theta > 1e-10) ? vy / (v * sin_theta) : 0.0;

    // Euler rotation (equation 14 of LoKI-MC paper)
    vx = v_new * (-sin_chi * std::sin(eta) * sin_phi
                 + sin_chi * std::cos(eta) * cos_theta * cos_phi
                 + cos_chi * sin_theta * cos_phi);

    vy = v_new * ( sin_chi * std::sin(eta) * cos_phi
                 + sin_chi * std::cos(eta) * cos_theta * sin_phi
                 + cos_chi * sin_theta * sin_phi);

    vz = v_new * (-sin_chi * std::cos(eta) * sin_theta
                 + cos_chi * cos_theta);
}

//Inelastic collision - fixed energ loss
void collision_inelastic(double& vx, double& vy, double& vz,
                         double threshold, std::mt19937& rng) {

    double v2  = vx*vx + vy*vy + vz*vz;
    double v   = std::sqrt(v2);
    double eps = 0.5 * electron_mass * v2;

    double eps_after = eps - threshold * elementary_charge;
    if (eps_after < 0) { eps_after = 0; }

    double v_new = std::sqrt(2.0 * eps_after / electron_mass);

    // Scattering angles
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    double cos_chi = 1.0 - 2.0 * uni(rng);
    double sin_chi = std::sqrt(1.0 - cos_chi*cos_chi);
    double eta     = 2.0 * M_PI * uni(rng);

    // Polar angles of velocity before collision
    double cos_theta = vz / v;
    double sin_theta = std::sqrt(vx*vx + vy*vy) / v;
    double cos_phi   = (sin_theta > 1e-10) ? vx / (v * sin_theta) : 1.0;
    double sin_phi   = (sin_theta > 1e-10) ? vy / (v * sin_theta) : 0.0;

    // Euler rotation
    vx = v_new * (-sin_chi * std::sin(eta) * sin_phi
                 + sin_chi * std::cos(eta) * cos_theta * cos_phi
                 + cos_chi * sin_theta * cos_phi);

    vy = v_new * ( sin_chi * std::sin(eta) * cos_phi
                 + sin_chi * std::cos(eta) * cos_theta * sin_phi
                 + cos_chi * sin_theta * sin_phi);

    vz = v_new * (-sin_chi * std::cos(eta) * sin_theta
                 + cos_chi * cos_theta);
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
    int N_Steps  = 1e9;
    double vx    = 0.0, vy = 0.0, vz = 0.0;
    double E_Field = EN * N_GAS * 1e-21;
    double az    = -(elementary_charge / electron_mass) * E_Field;

    // Random number generator
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    // Start clock
    auto start = std::chrono::high_resolution_clock::now();

    // Read collision processes
    auto processes = read_lxcat(lxcat_file);

    // Derive table path from gas name
    std::string gas_name   = get_gas_name(lxcat_file);
    std::string table_path = gas_name + "_lookup_table.txt";

    std::cout << "Gas:        " << gas_name   << "\n";
    std::cout << "Table path: " << table_path << "\n";
    std::cout << "Exists:     " << std::filesystem::exists(table_path) << "\n";

    if (!std::filesystem::exists(table_path)) {
        std::cout << "Lookup table not found. Building...\n";
        build_table(processes, 1e-3, 100.0, 10000, table_path, nu);
    } else {
        std::cout << "Lookup table found. Skipping build.\n";
    }

    // Load the lookup table into memory
    auto table = load_table(table_path, processes.size());
    
    // // Debug CDF at 0.5 eV
    // double eps_debug = 0.5;
    // int lo = 0, hi = table.n_points - 1;
    // while (hi - lo > 1) {
    //     int mid = (lo + hi) / 2;
    //     if (table.energy[mid] < eps_debug) lo = mid;
    //     else hi = mid;
    // }
    // std::cout << "\nCDF at 0.5 eV:\n";
    // for (int j = 0; j < table.n_processes; j++)
    //     std::cout << "  process " << j << " (" << processes[j].name 
    //             << "): " << table.cdf[j][lo] << "\n";


    // Debug: print the loaded processes and some table info
    
    // std::cout << "Total processes found: " << processes.size() << "\n\n";

    // for (const auto& p : processes) {
    //     std::cout << "Type:      " << p.type      << "\n"
    //               << "Name:      " << p.name      << "\n"
    //               << "Threshold: " << p.threshold << " eV\n"
    //               << "Points:    " << p.energy.size() << "\n"
    //               << "---\n";
    // }

    // // Sanity check
    // std::cout << "Table loaded: " << table.n_points    << " points, "
    //                           << table.n_processes  << " processes\n";
    // std::cout << "First energy: " << table.energy.front() << " eV\n";
    // std::cout << "Last energy:  " << table.energy.back()  << " eV\n";

    
    //Vector to storage the count of each process
    std::vector<int> collision_count(processes.size(), 0);
    int null_count = 0;

    //EEDF Calc
    int n_bins = 200;
    double eps_max_hist = 35.0; //eV
    double d_eps = eps_max_hist / n_bins; 
    std::vector<double> hist(n_bins, 0.0);
    
    //Swarm Parameters
    double sum_vz   = 0.0;  // for drift velocity
    double sum_eps  = 0.0;  // for mean energy
    double total_time = 0.0;
    int n_ion = 0;

    // Simulation loop
    for (int step = 0; step < N_Steps; step++) {
        // 1. Sample free flight time
        double r;
        do {
            r = uni(rng);
        } while (r == 0.0 || r == 1.0);

        double dt = -std::log(r) / nu;

        // 2. Update velocity and compute energy
        vz += az * dt;
        double eps = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz) / elementary_charge;

        sum_vz    += vz;
        sum_eps   += eps;
        total_time += dt;
        
        //std::cout << "Step " << step << " | eps = " << eps << " eV | dt = " << dt << "\n"; //Debug
        
        // 3. Clamp energy to table range
        if (eps < table.energy.front()) eps = table.energy.front();
        if (eps > table.energy.back())  eps = table.energy.back();

        // 4. Direct log-indexing 
        int idx = (int)(std::log(eps / table.energy.front()) / std::log(table.energy.back() / table.energy.front())* (table.n_points - 1));
        idx = std::max(0, std::min(idx, table.n_points - 1));

        // // 5. Quick null collision check
        // double real_prob = table.cdf[table.n_processes - 1][idx];
        // if (r > real_prob) {
        //     null_count++;
        //     // EEDF filling for null collision too
        //     if (eps >= 0 && eps < eps_max_hist)
        //         hist[(int)(eps / d_eps)]++;
        //     continue;
        // }
        
        // 6. Sample collision type
        r = uni(rng);
        int collision = -1; // null collision
        for (int j = 0; j < table.n_processes; j++) {
            if (r < table.cdf[j][idx]) {
                collision = j;
                break;
            }
        }

        // 7. Apply collision
        if (collision == -1) {
            // null collision — do nothing

        } else if (processes[collision].type == "EFFECTIVE") {
            // elastic — mass ratio m_e / M_CO2
            constexpr double M_CO2 = 44.01 * 1.6605e-27; // kg
            collision_elastic(vx, vy, vz, electron_mass / M_CO2, rng);

        } else if (processes[collision].type == "IONIZATION") {
            // ionization — energy shared equally
            double eps = 0.5 * electron_mass * (vx*vx + vy*vy + vz*vz);
            double threshold_J = processes[collision].threshold * elementary_charge;
            double eps_after = (eps - threshold_J) / 2.0;
            if (eps_after < 0) eps_after = 0;
            double V = std::sqrt(2.0 * eps_after / electron_mass);
            std::uniform_real_distribution<double> angle(0.0, 2.0 * M_PI);
            double theta = angle(rng);
            vx = V * std::cos(theta);
            vy = V * std::sin(theta);

        } else {
            // excitation — inelastic with threshold energy loss
            collision_inelastic(vx, vy, vz, processes[collision].threshold, rng);
        }
    // Temporary debug — print every 100 steps
        // if (step % 10000 == 0) {
        //     std::cout << "Step " << step 
        //             << " | eps = " << eps 
        //             << " eV | collision = " << collision << "\n";
        // }
        if (collision == -1) null_count++;
        else collision_count[collision]++;

        if (collision == 14) n_ion++; // ionisation

        //EEDF filling
        if (eps < eps_max_hist && eps >= 0){
            int bin = int(eps / d_eps);
            hist[bin]++;
        }
    }

    std::cout << "Null: " << null_count << "\n";
    for (int j = 0; j < (int)processes.size(); j++)
        std::cout << "Process " << j << " (" << processes[j].name << "): " << collision_count[j] << "\n";
        
    //EEDF Normalization
    double sum = 0.0;
    for (int i = 0;i < n_bins; i++){
        sum += hist[i];
    }
    
    std::ofstream eedf_file("eedf.txt");
    eedf_file << "# eps_mid(eV)  f(eps)\n";
    
    for (int i = 0; i < n_bins; i++) {
        double eps_mid = (i + 0.5) * d_eps;
        double f = hist[i] / (sum * d_eps);
        eedf_file << eps_mid << "\t" << f << "\n";
    }
    std::cout << "EEDF written to eedf.txt\n";

    // Swarm parameters output
    double vd       = sum_vz / N_Steps;
    double mean_eps = sum_eps / N_Steps;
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