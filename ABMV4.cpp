#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <cerrno>
#include <fstream>
#include <iomanip>
#include <limits>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

// Version control
static const std::string MODEL_VERSION = "ABMV4";
static const std::string MODEL_SCHEMA_REVISION = "aggregate_amr_calibrated_v1";

// Agent-based model of pneumococcal carriage/disease and antimicrobial resistance in England.
// Scope: 10 English city units, community and hospital transmission, IMD 2025 deprivation quintiles, deprivation-ranked catchments,
// antibiotic-use and resistance tracking, vaccination, antimicrobial stewardship, reduced hospital admission, a public health awareness campaign
// and customisable combinations of interventions.
//
// Input files:
//     --params params_base.csv
//     --city_states city_states_actual_population.csv (or city_states_scaled_population.csv for exploratory analysis)
//     --age_comp age_composition.csv
//     --mobility mobility_matrix.csv
//     --ses_dist ses_distribution.csv
//     --ses_mixing ses_mixing_matrix.csv
//     --catchment_dist catchment_distribution.csv
//     --catchment_mixing catchment_mixing_matrix.csv
//     --out_prefix outputs/ABMV4
//
// Default initial conditions use actual city population counts for the ten modelled English city units. 
// For faster exploratory runs, use --population_mode scaled to initialise a reduced-size population that preserves city-level compartment proportions.
//
// Build:
//   g++ -O3 -std=c++17 ABMV4.cpp -o ABMV4
//
// Independent intervention toggles for scaled population:
//   ./ABMV4 --scenario stewardship --runs 1000 --days 1825 --population_mode scaled --stewardship_on true
//   ./ABMV4 --scenario lower_admission --runs 1000 --days 1825 --population_mode scaled --lower_admission_on true
//   ./ABMV4 --scenario awareness --runs 1000 --days 1825 --population_mode scaled --awareness_on true
//   ./ABMV4 --scenario new_vaccine --runs 1000 --days 1825 --population_mode scaled --vacc_on true --vacc_initialise_at_target false
//   ./ABMV4 --scenario vaccine --runs 1000 --days 1825 --population_mode scaled --vacc_on true -- vacc_initialise_at_target true
//   ./ABMV4 --scenario combined --runs 1000 --days 1825 --population_mode scaled --stewardship_on true --lower_admission_on true --vacc_on true --vacc_initialise_at_target false --awareness_on true
//   ./ABMV4 --scenario full_combined --runs 1000 --days 1825 --population_mode scaled --stewardship_on true --lower_admission_on true --vacc_on true --vacc_initialise_at_target true --awareness_on true

// Independent intervention toggles for real population:
//   ./ABMV4 --scenario stewardship --runs 1000 --days 1825 --population_mode real --stewardship_on true
//   ./ABMV4 --scenario lower_admission --runs 1000 --days 1825 --population_mode real --lower_admission_on true
//   ./ABMV4 --scenario awareness --runs 1000 --days 1825 --population_mode real --awareness_on true
//   ./ABMV4 --scenario new_vaccine --runs 1000 --days 1825 --population_mode real --vacc_on true --vacc_initialise_at_target false
//   ./ABMV4 --scenario vaccine --runs 1000 --days 1825 --population_mode real --vacc_on true -- vacc_initialise_at_target true
//   ./ABMV4 --scenario combined --runs 1000 --days 1825 --population_mode real --stewardship_on true --lower_admission_on true --vacc_on true --vacc_initialise_at_target false --awareness_on true
//   ./ABMV4 --scenario full_combined --runs 1000 --days 1825 --population_mode real --stewardship_on true --lower_admission_on true --vacc_on true --vacc_initialise_at_target true --awareness_on true


// ---------------------- Utility Helpers ----------------------

static inline std::string trim(const std::string& s) {
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    size_t e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

static inline std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return s;
}

std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool in_quote = false;
    for (char ch : line) {
        if (ch == '"') in_quote = !in_quote;
        else if (ch == ',' && !in_quote) { out.push_back(trim(cur)); cur.clear(); }
        else cur.push_back(ch);
    }
    out.push_back(trim(cur));
    return out;
}

bool looks_numeric(const std::string& s) {
    if (s.empty()) return false;
    char* end = nullptr;
    std::strtod(s.c_str(), &end);
    return end != s.c_str() && *end == '\0';
}

double clamp_prob(double x) {
    if (x < 0.0) return 0.0;
    if (x > 1.0) return 1.0;
    return x;
}

// Create the parent directory for an output prefix.
bool create_one_directory(const std::string& path, std::string& error_message) {
    if (path.empty() || path == "/") return true;

    errno = 0;
#ifdef _WIN32
    const int result = _mkdir(path.c_str());
#else
    const int result = ::mkdir(path.c_str(), 0755);
#endif

    if (result == 0 || errno == EEXIST) return true;

    error_message = "could not create directory '" + path +
                    "' (errno " + std::to_string(errno) + ")";
    return false;
}

bool ensure_parent_directory(const std::string& file_prefix,
                             std::string& error_message) {
    const std::size_t separator = file_prefix.find_last_of("/\\");
    if (separator == std::string::npos) return true;

    std::string directory = file_prefix.substr(0, separator);
    if (directory.empty()) return true;

    std::replace(directory.begin(), directory.end(), '\\', '/');

    std::string current;
    std::size_t position = 0;

#ifdef _WIN32
    if (directory.size() >= 2 && directory[1] == ':') {
        current = directory.substr(0, 2);
        position = 2;
        if (position < directory.size() && directory[position] == '/') {
            ++position;
        }
    } else
#endif
    if (!directory.empty() && directory[0] == '/') {
        current = "/";
        position = 1;
    }

    while (position <= directory.size()) {
        const std::size_t next = directory.find('/', position);
        const std::size_t length =
            (next == std::string::npos) ? std::string::npos : next - position;
        const std::string component = directory.substr(position, length);

        if (!component.empty()) {
            if (!current.empty() && current.back() != '/') current += '/';
            current += component;
            if (!create_one_directory(current, error_message)) return false;
        }

        if (next == std::string::npos) break;
        position = next + 1;
    }

    return true;
}

template <std::size_t N>
std::array<double, N> normalise_array(std::array<double, N> a) {
    double s = 0.0;
    for (double v : a) s += std::max(0.0, v);
    if (s <= 0.0) {
        for (auto& v : a) v = 1.0 / static_cast<double>(N);
    } else {
        for (auto& v : a) v = std::max(0.0, v) / s;
    }
    return a;
}


// ---------------------- Model Compartment Coding ----------------------

enum Compartment {
    S_C = 0, S_H = 1, E_CN = 2, E_CR = 3, E_HN = 4, E_HR = 5,
    I_CN = 6, I_CR = 7, I_HN = 8, I_HR = 9, H_CN = 10, H_CR = 11,
    R_C = 12, R_H = 13, N_COMP = 14
};

enum AcquisitionOrigin {
    ORIGIN_NONE = -1,
    ORIGIN_COMMUNITY = 0,
    ORIGIN_HOSPITAL = 1
};

const std::vector<std::string> COMP_NAMES = {
    "S_C", "S_H", "E_CN", "E_CR", "E_HN", "E_HR",
    "I_CN", "I_CR", "I_HN", "I_HR", "H_CN", "H_CR", "R_C", "R_H"
};

const int N_SES = 5;       // Number of IMD quintiles: 0 = most deprived, 4 = least deprived
const int N_CATCH = 5;     // Number of within-city catchment strata
const int N_COMM = 6;      // S_C, E_CN, E_CR, I_CN, I_CR, R_C
const std::array<int, N_COMM> COMM_COMPS = {S_C, E_CN, E_CR, I_CN, I_CR, R_C};
const std::array<std::string, N_COMM> COMM_NAMES = {"S_C", "E_CN", "E_CR", "I_CN", "I_CR", "R_C"};

bool is_community_comp(int c) { return c == S_C || c == E_CN || c == E_CR || c == I_CN || c == I_CR || c == R_C; }
bool is_mobile_comp(int c) { return c == S_C || c == E_CN || c == E_CR; }

int initial_acquisition_origin(int compartment) {
    if (compartment == E_CN || compartment == E_CR ||
        compartment == I_CN || compartment == I_CR ||
        compartment == H_CN || compartment == H_CR) {
        return ORIGIN_COMMUNITY;
    }
    if (compartment == E_HN || compartment == E_HR ||
        compartment == I_HN || compartment == I_HR) {
        return ORIGIN_HOSPITAL;
    }
    return ORIGIN_NONE;
}


// ---------------------- Agent and Inputs ----------------------

struct Agent {
    int id;
    int home_city;
    int current_city;
    int compartment;
    int child_dose;       // 0, 1, 2
    bool elderly_vacc;
    bool ic_booster;
    int age_group;        // 0 = child 0-2, 1 = general 3-64, 2 = elderly 65+
    bool immunocompromised;
    int age_days;

    // Community-only heterogeneity layer. 
    // Individuals returning from hospital re-enter their home community stratum.
    // These attributes modify contact, vaccination uptake and community-care probabilities only while the agent is in a community compartment.
    int ses_quintile;     // 0 = most deprived, 4 = least deprived
    int home_catchment;   // 0...N_CATCH-1, within-city spatial/catchment stratum
    int current_catchment;
    double x;             // unit-square coordinate within the current city
    double y;

    // Origin of the current pneumococcal carriage/disease episode.
    // This is tracked independently from current setting so imported community carriage is not misclassified as hospital-acquired after admission.
    int acquisition_origin; // -1 = none/recovered, 0 = community, 1 = hospital

    // For antibiotic courses, abx_days_remaining includes the current treatment day. 
    // Symptomatic treatment is assessed at most once in each setting during an infection episode (community and hospital).
    int abx_days_remaining = 0;
    bool community_treatment_assessed = false;
    bool hospital_treatment_assessed = false;

    // Agents are retained after death, and all model loops then skip these inactive agents. 
    // Newborns receive new unique IDs and are appended.
    bool alive = true;
};

struct AgeComposition {
    // Four mutually exclusive shares of the total city population.
    // prop_general denotes non-immunocompromised agents aged 3-64.
    // prop_immunocompromised denotes immunocompromised agents aged 3-64.
    // The four values are normalised to sum to 1.
    double prop_child = 0.04;
    double prop_general = 0.80;
    double prop_immunocompromised = 0.04;
    double prop_elderly = 0.12;
};

AgeComposition normalise_age_composition(AgeComposition c, const std::string& label = "") {
    c.prop_child = std::max(0.0, c.prop_child);
    c.prop_general = std::max(0.0, c.prop_general);
    c.prop_immunocompromised = std::max(0.0, c.prop_immunocompromised);
    c.prop_elderly = std::max(0.0, c.prop_elderly);

    double total = c.prop_child + c.prop_general +
                   c.prop_immunocompromised + c.prop_elderly;

    if (total <= 0.0) {
        if (!label.empty()) {
            std::cerr << "Warning: age composition for " << label
                      << " had no positive values. Using 0.04, 0.80, 0.04, 0.12.\n";
        }
        return {0.04, 0.80, 0.04, 0.12};
    }

    if (std::fabs(total - 1.0) > 1e-8 && !label.empty()) {
        std::cerr << "Warning: age composition for " << label
                  << " summed to " << total
                  << "; values were normalised to sum to 1.\n";
    }

    c.prop_child /= total;
    c.prop_general /= total;
    c.prop_immunocompromised /= total;
    c.prop_elderly /= total;
    return c;
}

double adult_immunocompromised_probability(const AgeComposition& c) {
    // Probability of immunocompromised status is conditional on entering the combined 3-64-year general population.
    double adult_total = c.prop_general + c.prop_immunocompromised;
    if (adult_total <= 0.0) return 0.0;
    return clamp_prob(c.prop_immunocompromised / adult_total);
}

struct Params {
    // Transmission / acquisition coefficients.
    double beta_CN = 0.080, beta_CR = 0.080, beta_HN = 0.16, beta_HR = 0.16;

    // Net progression from exposed/colonised to symptomatic disease.
    double delta_CN = 0.015, delta_CR = 0.020, delta_HN = 0.025, delta_HR = 0.033;

    // Hospitalisation probabilities for community-acquired disease.
    double theta_CN = 0.035, theta_CR = 0.060;

    // Recovery probabilities per day.
    double rho_CN = 0.200, rho_CR = 0.167;
    double rho_CHN = 0.1044, rho_CHR = 0.0870;
    double rho_HN = 0.1044, rho_HR = 0.0870;

    // Waning, hospital flow, antibiotic exposure/selection.
    double omega = 1.0 / 90.0;
    double kappa = 0.0005;    // community susceptible -> hospital susceptible for non-pneumococcal reasons
    double gamma = 0.2873;    // hospital susceptible -> community susceptible for non-pneumococcal reasons
    double phi_H = 0.70;

    // Resistance selection is evaluated once when an antibiotic course starts.
    // alpha_C/H are per-course probabilities conditional on antibiotic exposure.
    double alpha_C = 0.06, alpha_H = 0.12;
    bool resistance_parameters_calibrated = true;

    // Probability that a symptomatic pneumococcal episode starts an antibiotic course when first assessed in that setting.
    double ABX_C = 0.60, ABX_H = 0.95;

    // Background/incidental antibiotic-course initiation while pneumococcal carriage is present.
    double background_ABX_C = 0.00171;
    double background_ABX_H = 0.0746;

    // A 5-day generic antibiotic course is used as the base duration.
    int abx_course_days_C = 5;
    int abx_course_days_H = 5;

    // Antibiotic-mediated carriage clearance.
    double abx_carriage_clear_mult_N = 1.71;
    double abx_carriage_clear_mult_R = 1.40;

    double travel_prob = 0.05;
    double return_home_prob = 0.80;

    // Demographic turnover.
    bool demography_on = true;
    double annual_birth_rate = 0.009684528003193443;
    double mortality_q0 = 0.004318;
    double mortality_q1_4 = 0.00013775;
    double mortality_q5_14 = 0.00008440;
    double mortality_q15_24 = 0.00029795;
    double mortality_q25_44 = 0.000848275;
    double mortality_q45_64 = 0.004403825;
    double mortality_q65_74 = 0.01514330;
    double mortality_q75_84 = 0.04311275;
    double mortality_q85_94 = 0.14155435;
    double mortality_q95plus = 0.29518858333333337;

    // Clinical age-group boundaries.
    int child_clinical_max_age_days = 3 * 365;
    int elderly_min_age_days = 65 * 365;
    int initial_elderly_max_age_days = 90 * 365;

    // Transmission-pathway and resistance-selection tracing.
    bool pathway_tracking_on = true;
    int pathway_bin_days = 365;
    bool minimal_output = false;

    // Age-based clinical risk multipliers for progression and hospitalisation.
    double prog_child_mult = 2.00, prog_elderly_mult = 1.80, prog_ic_mult = 1.60;
    double theta_child_mult = 1.50, theta_elderly_mult = 2.00, theta_ic_mult = 1.80;

    // Socioeconomic multipliers applied only to community-layer processes.
    // q1 = most deprived, q5 = least deprived.
    double ses_prog_q1_mult = 1.20, ses_prog_q2_mult = 1.10, ses_prog_q3_mult = 1.00, ses_prog_q4_mult = 0.95, ses_prog_q5_mult = 0.90;
    double ses_theta_q1_mult = 1.25, ses_theta_q2_mult = 1.10, ses_theta_q3_mult = 1.00, ses_theta_q4_mult = 0.95, ses_theta_q5_mult = 0.90;
    double ses_abx_q1_mult = 1.274, ses_abx_q2_mult = 1.119, ses_abx_q3_mult = 0.983,
           ses_abx_q4_mult = 0.864, ses_abx_q5_mult = 0.759;
    double ses_vacc_q1_mult = 0.85, ses_vacc_q2_mult = 0.95, ses_vacc_q3_mult = 1.00, ses_vacc_q4_mult = 1.05, ses_vacc_q5_mult = 1.10;

    // Default contact affinity.
    double ses_mixing = 0.60;
    double catch_mixing = 0.70;
    bool catchment_from_ses = true;
    double catchment_ses_match = 0.70; // probability that spatial catchment is aligned with home IMD quintile

    // Intervention toggles
    bool stewardship_on = false;
    bool lower_admission_on = false;
    bool awareness_on = false;

    // Stewardship reduces antibiotic-course initiation and conditional selection pressure.
    // The exposure multipliers are applied to both background course starts and symptomatic treatment-course initiation.
    // Alpha multipliers act on the per-course probability of selecting resistance.
    double stewardship_ABX_C_mult = 0.812;
    double stewardship_ABX_H_mult = 0.757;
    double stewardship_alpha_C_mult = 0.811;
    double stewardship_alpha_H_mult = 0.734;

    // Lower hospital admission for clinically suitable pneumococcal disease.
    double lower_admission_theta_CN_mult = 0.65;
    double lower_admission_theta_CR_mult = 0.65;

    // Public health awareness campaign.
    double awareness_beta_C_mult = 0.86;

    // Vaccination intervention parameters.
    // vacc_on is the single switch controlling whether the vaccination programme is epidemiologically active.
    bool vacc_on = false;
    bool targeted_vaccination = false; // optional spatial/SES targeted scenario
    int priority_ses = -1;             // 0..4, or -1 for all SES strata
    int priority_catchment = -1;       // 0..N_CATCH-1, or -1 for all catchments
    double target_child_d1 = 0.95; 
    double target_child_d2 = 0.95; 
    double target_elderly = 0.85; 
    double target_ic = 0.75;
    int child_dose1_day = 112;   // 16 weeks
    int child_dose2_day = 365;   // 1 year

    // Vaccination scenario timing.
    // vacc_initialise_at_target=true represents an established, existing programme already operating at the beginning of follow-up. 
    // false represents introduction of a new programme, with catch-up uptake accumulated over vacc_rollout_days.
    bool vacc_initialise_at_target = false;
    int vacc_start_day = 0;
    int vacc_rollout_days = 365;

    // Optional epidemiological burn-in. 
    // During burn-in, baseline disease dynamics and seasonality are simulated without interventions, vaccination or ageing.
    int burn_in_days = 0;

    // Age-related transmission structure. 
    // 1.0 are defaults indicating equal contact carriage probability.
    // Increase child_source_mult and/or child_recipient_mult to represent children acting as a higher-contact carriage reservoir and to recover indirect vaccine effects.
    int preschool_max_age_days = 5 * 365;   // ages 0-4
    int school_max_age_days = 18 * 365;     // ages 5-17
    double child_source_mult = 1.0;
    double school_source_mult = 1.0;
    double adult_source_mult = 1.0;
    double elderly_source_mult = 1.0;
    double child_recipient_mult = 3.0;
    double school_recipient_mult = 1.5;
    double adult_recipient_mult = 1.0;
    double elderly_recipient_mult = 1.0;

    // Spontaneous clearance of pneumococcal carriage (i.e., not every colonised agent eventually progressed to symptomatic disease).
    double carriage_clear_child = 1.0 / 51.0;
    double carriage_clear_school = 1.0 / 25.0;
    double carriage_clear_adult = 1.0 / 19.0;
    double carriage_clear_elderly = 1.0 / 19.0;
    double carriage_clear_hospital_mult = 1.0;
    bool carriage_clear_to_recovered = false; // false: E->S; true: E->R

    // In an established infant programme, children already older than the routine dose ages can still carry vaccine-derived protection from doses received before model entry.
    int established_child_vacc_max_age_days = 5 * 365;
    int rollout_child_catchup_max_age_days = 5 * 365;


    // Annual forcing to represent recurrent seasonal waves.
    bool seasonality_on = true;
    double seasonal_beta_amp = 0.00;    // proportional amplitude
    double seasonal_delta_amp = 0.575;  // seasonal forcing on progression to disease
    int seasonal_peak_day = 23;         // peak day within a 365-day model year (peak in winter)

    double VE_child1_acq = 0.30, VE_child1_prog = 0.60, VE_child1_hosp = 0.35;
    double VE_child2_acq = 0.60, VE_child2_prog = 0.90, VE_child2_hosp = 0.65;
    double VE_elderly_acq = 0.30, VE_elderly_prog = 0.40, VE_elderly_hosp = 0.35;
    double VE_ic_boost_acq = 0.30, VE_ic_boost_prog = 0.13, VE_ic_boost_hosp = 0.25;

    // Reduction in onward infectious pressure among breakthrough carriers/cases.
    double VE_child1_source = 0.20;
    double VE_child2_source = 0.39;
    double VE_elderly_source = 0.00;
    double VE_ic_boost_source = 0.00;

    // Optional aggregate proxy for vaccine-associated serotype replacement.
    // 1.0 retains the base assumption that resistant and non-resistant phenotypes receive the same vaccine-mediated acquisition/source-pressure reduction.
    double vacc_resistant_effect_scale = 1.0;

    // Simulation controls.
    int days = 1825;
    int runs = 1000;
    int seed = 123;
    int write_every = 1;
    int run_offset = 0; // supports independent single-run jobs in parallel workflows
    std::string population_mode = "real"; // "real" by default; "scaled" for faster exploratory runs
};

struct EventCounts {
    long long acq_CN = 0, acq_CR = 0, acq_HN = 0, acq_HR = 0;
    long long prog_CN = 0, prog_CR = 0, prog_HN = 0, prog_HR = 0;
    long long hosp_CN = 0, hosp_CR = 0;
    long long recov_C = 0, recov_H = 0;
    long long selected_C = 0, selected_H = 0;
    long long abx_C = 0, abx_H = 0;                 // antibiotic-exposed agent-days
    long long abx_courses_C = 0, abx_courses_H = 0; // antibiotic course starts
    long long nonpneu_admit = 0, nonpneu_discharge = 0;
    long long clear_CN = 0, clear_CR = 0, clear_HN = 0, clear_HR = 0;
    long long vacc_child1 = 0, vacc_child2 = 0, vacc_elderly = 0, vacc_ic = 0;
    long long births = 0, deaths = 0;
};

// Cumulative hospital-linked symptomatic-disease endpoints.
// A severe/hospital-linked event is either:
//   (1) hospital admission of community symptomatic disease (hosp_CN / hosp_CR), or
//   (2) symptomatic progression occurring in hospital (prog_HN / prog_HR).
struct CumulativeResistanceEndpoints {
    long long severe_nonres_events = 0;
    long long severe_res_events = 0;
};

struct SourceGroupKey {
    int home_city = -1;
    int ses = -1;
    int home_catchment = -1;
    int current_catchment = -1;
    int acquisition_origin = ORIGIN_NONE;

    bool operator<(const SourceGroupKey& other) const {
        return std::tie(home_city, ses, home_catchment, current_catchment, acquisition_origin) <
               std::tie(other.home_city, other.ses, other.home_catchment,
                        other.current_catchment, other.acquisition_origin);
    }
};

struct SourceContribution {
    SourceGroupKey key;
    double cumulative_weight = 0.0;
};

struct SourceDistribution {
    std::vector<SourceContribution> groups;
    double total_weight = 0.0;
};

struct PathwayKey {
    int setting = 0; // 0 community, 1 hospital
    int strain = 0;  // 0 non-resistant, 1 resistant
    int source_origin = ORIGIN_NONE;
    int source_home_city = -1;
    int source_current_city = -1;
    int source_ses = -1;
    int source_home_catchment = -1;
    int source_current_catchment = -1;
    int recipient_home_city = -1;
    int recipient_current_city = -1;
    int recipient_ses = -1;
    int recipient_home_catchment = -1;
    int recipient_current_catchment = -1;

    bool operator<(const PathwayKey& other) const {
        return std::tie(setting, strain, source_origin, source_home_city,
                        source_current_city, source_ses, source_home_catchment,
                        source_current_catchment, recipient_home_city,
                        recipient_current_city, recipient_ses,
                        recipient_home_catchment, recipient_current_catchment) <
               std::tie(other.setting, other.strain, other.source_origin,
                        other.source_home_city, other.source_current_city,
                        other.source_ses, other.source_home_catchment,
                        other.source_current_catchment, other.recipient_home_city,
                        other.recipient_current_city, other.recipient_ses,
                        other.recipient_home_catchment,
                        other.recipient_current_catchment);
    }
};

struct ResistanceStratumKey {
    int setting = 0; // 0 community, 1 hospital
    int stage = 0;   // 0 colonised/exposed, 1 symptomatic
    int strain = 0;  // 0 non-resistant, 1 resistant
    int home_city = -1;
    int current_city = -1;
    int ses = -1;
    int home_catchment = -1;
    int current_catchment = -1;

    bool operator<(const ResistanceStratumKey& other) const {
        return std::tie(setting, stage, strain, home_city, current_city, ses,
                        home_catchment, current_catchment) <
               std::tie(other.setting, other.stage, other.strain,
                        other.home_city, other.current_city, other.ses,
                        other.home_catchment, other.current_catchment);
    }
};

struct ResistanceStratumCounts {
    long long antibiotic_course_starts = 0;
    long long antibiotic_exposure_days = 0;
    long long selection_events = 0;
};

using PathwayCounts = std::map<PathwayKey, long long>;
using ResistanceCounts = std::map<ResistanceStratumKey, ResistanceStratumCounts>;

struct FOI {
    // community[city][SES][catchment][0 = non-resistant, 1 = resistant]
    std::vector<std::vector<std::vector<std::array<double, 2>>>> community;
    // hospital[city][0 = non-resistant, 1 = resistant]
    std::vector<std::array<double, 2>> hospital;

    // Conditional source-stratum distributions used only after an acquisition has occurred.
    std::vector<std::vector<std::vector<std::array<SourceDistribution, 2>>>>
        community_sources;
    std::vector<std::array<SourceDistribution, 2>> hospital_sources;
};

std::mt19937 rng(123);
std::mt19937 demography_rng(1000123);
std::mt19937 trace_rng(2000123);
std::uniform_real_distribution<double> unif(0.0, 1.0);


// ---------------------- Parameter helpers ----------------------

std::array<double, N_SES> ses_prog_mults(const Params& p) { return {p.ses_prog_q1_mult, p.ses_prog_q2_mult, p.ses_prog_q3_mult, p.ses_prog_q4_mult, p.ses_prog_q5_mult}; }
std::array<double, N_SES> ses_theta_mults(const Params& p) { return {p.ses_theta_q1_mult, p.ses_theta_q2_mult, p.ses_theta_q3_mult, p.ses_theta_q4_mult, p.ses_theta_q5_mult}; }
std::array<double, N_SES> ses_abx_mults(const Params& p) { return {p.ses_abx_q1_mult, p.ses_abx_q2_mult, p.ses_abx_q3_mult, p.ses_abx_q4_mult, p.ses_abx_q5_mult}; }
std::array<double, N_SES> ses_vacc_mults(const Params& p) { return {p.ses_vacc_q1_mult, p.ses_vacc_q2_mult, p.ses_vacc_q3_mult, p.ses_vacc_q4_mult, p.ses_vacc_q5_mult}; }


// ---------------------- Parameter IO ----------------------

void set_param(Params& p, const std::string& key_raw, const std::string& value_raw) {
    std::string k = lower(trim(key_raw));
    std::string v = lower(trim(value_raw));
    double x = looks_numeric(v) ? std::stod(v) : 0.0;
    bool b = (v == "true" || v == "1" || v == "yes");

    if (k == "beta_cn") p.beta_CN = x; else if (k == "beta_cr") p.beta_CR = x;
    else if (k == "beta_hn") p.beta_HN = x; else if (k == "beta_hr") p.beta_HR = x;
    else if (k == "delta_cn") p.delta_CN = x; else if (k == "delta_cr") p.delta_CR = x;
    else if (k == "delta_hn") p.delta_HN = x; else if (k == "delta_hr") p.delta_HR = x;
    else if (k == "theta_cn") p.theta_CN = x; else if (k == "theta_cr") p.theta_CR = x;
    else if (k == "rho_cn") p.rho_CN = x; else if (k == "rho_cr") p.rho_CR = x;
    else if (k == "rho_chn") p.rho_CHN = x; else if (k == "rho_chr") p.rho_CHR = x;
    else if (k == "rho_hn") p.rho_HN = x; else if (k == "rho_hr") p.rho_HR = x;
    else if (k == "omega") p.omega = x; else if (k == "kappa") p.kappa = x;
    else if (k == "gamma") p.gamma = x; else if (k == "phi_h") p.phi_H = x;
    else if (k == "alpha_c") p.alpha_C = x; else if (k == "alpha_h") p.alpha_H = x;
    else if (k == "resistance_parameters_calibrated" || k == "amr_parameters_calibrated") p.resistance_parameters_calibrated = b;
    else if (k == "abx_c" || k == "symptomatic_abx_c" || k == "symptomatic_abx_prob_c") p.ABX_C = x;
    else if (k == "abx_h" || k == "symptomatic_abx_h" || k == "symptomatic_abx_prob_h") p.ABX_H = x;
    else if (k == "background_abx_c" || k == "background_abx_course_start_c") p.background_ABX_C = x;
    else if (k == "background_abx_h" || k == "background_abx_course_start_h") p.background_ABX_H = x;
    else if (k == "abx_course_days_c") p.abx_course_days_C = static_cast<int>(x);
    else if (k == "abx_course_days_h") p.abx_course_days_H = static_cast<int>(x);
    else if (k == "abx_carriage_clear_mult_n" || k == "abx_clear_mult_n") p.abx_carriage_clear_mult_N = x;
    else if (k == "abx_carriage_clear_mult_r" || k == "abx_clear_mult_r") p.abx_carriage_clear_mult_R = x;
    else if (k == "travel_prob" || k == "probtravel") p.travel_prob = x;
    else if (k == "return_home_prob" || k == "probreturn") p.return_home_prob = x;
    else if (k == "demography_on") p.demography_on = b;
    else if (k == "annual_birth_rate" || k == "birth_rate") p.annual_birth_rate = x;
    else if (k == "mortality_q0") p.mortality_q0 = x;
    else if (k == "mortality_q1_4") p.mortality_q1_4 = x;
    else if (k == "mortality_q5_14") p.mortality_q5_14 = x;
    else if (k == "mortality_q15_24") p.mortality_q15_24 = x;
    else if (k == "mortality_q25_44") p.mortality_q25_44 = x;
    else if (k == "mortality_q45_64") p.mortality_q45_64 = x;
    else if (k == "mortality_q65_74") p.mortality_q65_74 = x;
    else if (k == "mortality_q75_84") p.mortality_q75_84 = x;
    else if (k == "mortality_q85_94") p.mortality_q85_94 = x;
    else if (k == "mortality_q95plus") p.mortality_q95plus = x;
    else if (k == "child_clinical_max_age_days") p.child_clinical_max_age_days = static_cast<int>(x);
    else if (k == "elderly_min_age_days") p.elderly_min_age_days = static_cast<int>(x);
    else if (k == "initial_elderly_max_age_days") p.initial_elderly_max_age_days = static_cast<int>(x);
    else if (k == "pathway_tracking_on" || k == "trace_pathways") p.pathway_tracking_on = b;
    else if (k == "pathway_bin_days" || k == "trace_bin_days") p.pathway_bin_days = static_cast<int>(x);
    else if (k == "minimal_output" || k == "calibration_minimal_output") p.minimal_output = b;
    else if (k == "prog_child_mult") p.prog_child_mult = x; else if (k == "prog_elderly_mult") p.prog_elderly_mult = x;
    else if (k == "prog_ic_mult") p.prog_ic_mult = x; else if (k == "theta_child_mult") p.theta_child_mult = x;
    else if (k == "theta_elderly_mult") p.theta_elderly_mult = x; else if (k == "theta_ic_mult") p.theta_ic_mult = x;
    else if (k == "ses_prog_q1_mult") p.ses_prog_q1_mult = x; else if (k == "ses_prog_q2_mult") p.ses_prog_q2_mult = x;
    else if (k == "ses_prog_q3_mult") p.ses_prog_q3_mult = x; else if (k == "ses_prog_q4_mult") p.ses_prog_q4_mult = x;
    else if (k == "ses_prog_q5_mult") p.ses_prog_q5_mult = x;
    else if (k == "ses_theta_q1_mult") p.ses_theta_q1_mult = x; else if (k == "ses_theta_q2_mult") p.ses_theta_q2_mult = x;
    else if (k == "ses_theta_q3_mult") p.ses_theta_q3_mult = x; else if (k == "ses_theta_q4_mult") p.ses_theta_q4_mult = x;
    else if (k == "ses_theta_q5_mult") p.ses_theta_q5_mult = x;
    else if (k == "ses_abx_q1_mult") p.ses_abx_q1_mult = x; else if (k == "ses_abx_q2_mult") p.ses_abx_q2_mult = x;
    else if (k == "ses_abx_q3_mult") p.ses_abx_q3_mult = x; else if (k == "ses_abx_q4_mult") p.ses_abx_q4_mult = x;
    else if (k == "ses_abx_q5_mult") p.ses_abx_q5_mult = x;
    else if (k == "ses_vacc_q1_mult") p.ses_vacc_q1_mult = x; else if (k == "ses_vacc_q2_mult") p.ses_vacc_q2_mult = x;
    else if (k == "ses_vacc_q3_mult") p.ses_vacc_q3_mult = x; else if (k == "ses_vacc_q4_mult") p.ses_vacc_q4_mult = x;
    else if (k == "ses_vacc_q5_mult") p.ses_vacc_q5_mult = x;
    else if (k == "ses_mixing" || k == "sesmixing") p.ses_mixing = x; else if (k == "catch_mixing" || k == "catchmixing") p.catch_mixing = x;
    else if (k == "catchment_from_ses") p.catchment_from_ses = b; else if (k == "catchment_ses_match" || k == "catch_ses_match") p.catchment_ses_match = x;
    else if (k == "stewardship_abx_c_mult") p.stewardship_ABX_C_mult = x;
    else if (k == "stewardship_abx_h_mult") p.stewardship_ABX_H_mult = x;
    else if (k == "stewardship_alpha_c_mult") p.stewardship_alpha_C_mult = x;
    else if (k == "stewardship_alpha_h_mult") p.stewardship_alpha_H_mult = x;
    else if (k == "lower_admission_theta_cn_mult") p.lower_admission_theta_CN_mult = x;
    else if (k == "lower_admission_theta_cr_mult") p.lower_admission_theta_CR_mult = x;
    else if (k == "stewardship_on" || k == "antibiotic_stewardship_on") p.stewardship_on = b;
    else if (k == "lower_admission_on" || k == "reduced_admission_on" || k == "lower_hospital_admission_on") p.lower_admission_on = b;
    else if (k == "awareness_on" || k == "public_health_awareness_on" ||
             k == "awareness_campaign_on" || k == "public_health_campaign_on" ||
             k == "campaign_on") p.awareness_on = b;
    else if (k == "awareness_beta_c_mult" ||
             k == "public_health_awareness_beta_c_mult" ||
             k == "public_health_campaign_beta_c_mult" ||
             k == "campaign_beta_c_mult") p.awareness_beta_C_mult = x;
    else if (k == "vacc_on") p.vacc_on = b; else if (k == "targeted_vaccination") p.targeted_vaccination = b;
    else if (k == "priority_ses") p.priority_ses = static_cast<int>(x); else if (k == "priority_catchment") p.priority_catchment = static_cast<int>(x);
    // Legacy enhanced_* aliases are retained only as alternate names for the
    // vaccination-intervention coverage targets; they do not activate vaccination.
    else if (k == "enhanced_child_d1" || k == "target_child_d1" || k == "targetchild_d1") p.target_child_d1 = x;
    else if (k == "enhanced_child_d2" || k == "target_child_d2" || k == "targetchild_d2") p.target_child_d2 = x;
    else if (k == "enhanced_elderly" || k == "target_elderly" || k == "targetelderly") p.target_elderly = x;
    else if (k == "enhanced_ic" || k == "target_ic" || k == "targetic") p.target_ic = x;
    else if (k == "child_dose1_day" || k == "agechild_d1") p.child_dose1_day = static_cast<int>(x);
    else if (k == "child_dose2_day" || k == "agechild_d2") p.child_dose2_day = static_cast<int>(x);
    else if (k == "vacc_initialise_at_target" || k == "vacc_initialize_at_target") p.vacc_initialise_at_target = b;
    else if (k == "vacc_start_day" || k == "vaccination_start_day") p.vacc_start_day = static_cast<int>(x);
    else if (k == "vacc_rollout_days" || k == "vaccination_rollout_days") p.vacc_rollout_days = static_cast<int>(x);
    else if (k == "burn_in_days" || k == "burnin_days") p.burn_in_days = static_cast<int>(x);
    else if (k == "preschool_max_age_days") p.preschool_max_age_days = static_cast<int>(x);
    else if (k == "school_max_age_days") p.school_max_age_days = static_cast<int>(x);
    else if (k == "child_source_mult") p.child_source_mult = x;
    else if (k == "school_source_mult") p.school_source_mult = x;
    else if (k == "adult_source_mult") p.adult_source_mult = x;
    else if (k == "elderly_source_mult") p.elderly_source_mult = x;
    else if (k == "child_recipient_mult") p.child_recipient_mult = x;
    else if (k == "school_recipient_mult") p.school_recipient_mult = x;
    else if (k == "adult_recipient_mult") p.adult_recipient_mult = x;
    else if (k == "elderly_recipient_mult") p.elderly_recipient_mult = x;
    else if (k == "carriage_clear_child") p.carriage_clear_child = x;
    else if (k == "carriage_clear_school") p.carriage_clear_school = x;
    else if (k == "carriage_clear_adult") p.carriage_clear_adult = x;
    else if (k == "carriage_clear_elderly") p.carriage_clear_elderly = x;
    else if (k == "carriage_clear_hospital_mult") p.carriage_clear_hospital_mult = x;
    else if (k == "carriage_clear_to_recovered") p.carriage_clear_to_recovered = b;
    else if (k == "established_child_vacc_max_age_days") p.established_child_vacc_max_age_days = static_cast<int>(x);
    else if (k == "rollout_child_catchup_max_age_days") p.rollout_child_catchup_max_age_days = static_cast<int>(x);
    else if (k == "seasonality_on") p.seasonality_on = b;
    else if (k == "seasonal_beta_amp") p.seasonal_beta_amp = x;
    else if (k == "seasonal_delta_amp") p.seasonal_delta_amp = x;
    else if (k == "seasonal_peak_day") p.seasonal_peak_day = static_cast<int>(x);
    else if (k == "ve_child1_acq" || k == "vechild1_acq") p.VE_child1_acq = x; else if (k == "ve_child1_prog" || k == "vechild1_prog") p.VE_child1_prog = x;
    else if (k == "ve_child1_hosp" || k == "vechild1_hosp") p.VE_child1_hosp = x; else if (k == "ve_child2_acq" || k == "vechild2_acq") p.VE_child2_acq = x;
    else if (k == "ve_child2_prog" || k == "vechild2_prog") p.VE_child2_prog = x; else if (k == "ve_child2_hosp" || k == "vechild2_hosp") p.VE_child2_hosp = x;
    else if (k == "ve_elderly_acq" || k == "veelderly_acq") p.VE_elderly_acq = x; else if (k == "ve_elderly_prog" || k == "veelderly_prog") p.VE_elderly_prog = x;
    else if (k == "ve_elderly_hosp" || k == "veelderly_hosp") p.VE_elderly_hosp = x; else if (k == "ve_ic_boost_acq" || k == "veic_acq") p.VE_ic_boost_acq = x;
    else if (k == "ve_ic_boost_prog" || k == "veic_prog") p.VE_ic_boost_prog = x; else if (k == "ve_ic_boost_hosp" || k == "veic_hosp") p.VE_ic_boost_hosp = x;
    else if (k == "ve_child1_source" || k == "vechild1_source") p.VE_child1_source = x;
    else if (k == "ve_child2_source" || k == "vechild2_source") p.VE_child2_source = x;
    else if (k == "ve_elderly_source" || k == "veelderly_source") p.VE_elderly_source = x;
    else if (k == "ve_ic_boost_source" || k == "veic_source") p.VE_ic_boost_source = x;
    else if (k == "vacc_resistant_effect_scale" || k == "vacc_resistant_escape_scale") p.vacc_resistant_effect_scale = x;
    else if (k == "population_mode" || k == "pop_mode") p.population_mode = v;
    else if (k == "scaled_population" || k == "use_scaled_population") p.population_mode = b ? "scaled" : "real";
    else if (k == "days") p.days = static_cast<int>(x); else if (k == "runs") p.runs = static_cast<int>(x);
    else if (k == "seed") p.seed = static_cast<int>(x); else if (k == "write_every") p.write_every = std::max(1, static_cast<int>(x));
    else if (k == "run_offset") p.run_offset = static_cast<int>(x);
}

void read_params_csv(const std::string& path, Params& p) {
    if (path.empty()) return;
    std::ifstream in(path);
    if (!in) { std::cerr << "Warning: could not open parameter file " << path << ". Using defaults.\n"; return; }
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto fields = split_csv_line(line);
        if (fields.size() < 2) continue;
        if (lower(fields[0]) == "parameter" || lower(fields[0]) == "key") continue;
        set_param(p, fields[0], fields[1]);
    }
}

void finalise_vaccination_and_seasonality_params(Params& p) {
    p.target_child_d1 = clamp_prob(p.target_child_d1);
    p.target_child_d2 = std::min(clamp_prob(p.target_child_d2), p.target_child_d1);
    p.target_elderly = clamp_prob(p.target_elderly);
    p.target_ic = clamp_prob(p.target_ic);
    p.vacc_start_day = std::max(0, p.vacc_start_day);
    p.vacc_rollout_days = std::max(1, p.vacc_rollout_days);
    p.burn_in_days = std::max(0, p.burn_in_days);
    p.seasonal_beta_amp = std::max(0.0, std::min(0.95, p.seasonal_beta_amp));
    p.seasonal_delta_amp = std::max(0.0, std::min(0.95, p.seasonal_delta_amp));
    p.seasonal_peak_day = ((p.seasonal_peak_day % 365) + 365) % 365;
    p.preschool_max_age_days = std::max(1, p.preschool_max_age_days);
    p.school_max_age_days = std::max(p.preschool_max_age_days + 1, p.school_max_age_days);
    p.child_source_mult = std::max(0.0, p.child_source_mult);
    p.school_source_mult = std::max(0.0, p.school_source_mult);
    p.adult_source_mult = std::max(0.0, p.adult_source_mult);
    p.elderly_source_mult = std::max(0.0, p.elderly_source_mult);
    p.child_recipient_mult = std::max(0.0, p.child_recipient_mult);
    p.school_recipient_mult = std::max(0.0, p.school_recipient_mult);
    p.adult_recipient_mult = std::max(0.0, p.adult_recipient_mult);
    p.elderly_recipient_mult = std::max(0.0, p.elderly_recipient_mult);
    p.carriage_clear_child = clamp_prob(p.carriage_clear_child);
    p.carriage_clear_school = clamp_prob(p.carriage_clear_school);
    p.carriage_clear_adult = clamp_prob(p.carriage_clear_adult);
    p.carriage_clear_elderly = clamp_prob(p.carriage_clear_elderly);
    p.carriage_clear_hospital_mult = std::max(0.0, p.carriage_clear_hospital_mult);
    p.background_ABX_C = clamp_prob(p.background_ABX_C);
    p.background_ABX_H = clamp_prob(p.background_ABX_H);
    p.ABX_C = clamp_prob(p.ABX_C);
    p.ABX_H = clamp_prob(p.ABX_H);
    p.alpha_C = clamp_prob(p.alpha_C);
    p.alpha_H = clamp_prob(p.alpha_H);
    p.abx_course_days_C = std::max(1, p.abx_course_days_C);
    p.abx_course_days_H = std::max(1, p.abx_course_days_H);
    p.abx_carriage_clear_mult_N = std::max(0.0, p.abx_carriage_clear_mult_N);
    p.abx_carriage_clear_mult_R = std::max(0.0, p.abx_carriage_clear_mult_R);
    p.established_child_vacc_max_age_days = std::max(p.child_dose2_day, p.established_child_vacc_max_age_days);
    p.rollout_child_catchup_max_age_days = std::max(p.child_dose2_day, p.rollout_child_catchup_max_age_days);
    p.awareness_beta_C_mult = clamp_prob(p.awareness_beta_C_mult);
    p.VE_child1_source = clamp_prob(p.VE_child1_source);
    p.VE_child2_source = clamp_prob(p.VE_child2_source);
    p.VE_elderly_source = clamp_prob(p.VE_elderly_source);
    p.VE_ic_boost_source = clamp_prob(p.VE_ic_boost_source);
    p.vacc_resistant_effect_scale = clamp_prob(p.vacc_resistant_effect_scale);

    p.annual_birth_rate = clamp_prob(p.annual_birth_rate);
    p.mortality_q0 = clamp_prob(p.mortality_q0);
    p.mortality_q1_4 = clamp_prob(p.mortality_q1_4);
    p.mortality_q5_14 = clamp_prob(p.mortality_q5_14);
    p.mortality_q15_24 = clamp_prob(p.mortality_q15_24);
    p.mortality_q25_44 = clamp_prob(p.mortality_q25_44);
    p.mortality_q45_64 = clamp_prob(p.mortality_q45_64);
    p.mortality_q65_74 = clamp_prob(p.mortality_q65_74);
    p.mortality_q75_84 = clamp_prob(p.mortality_q75_84);
    p.mortality_q85_94 = clamp_prob(p.mortality_q85_94);
    p.mortality_q95plus = clamp_prob(p.mortality_q95plus);
    p.child_clinical_max_age_days = std::max(365, p.child_clinical_max_age_days);
    p.elderly_min_age_days = std::max(p.child_clinical_max_age_days + 1, p.elderly_min_age_days);
    p.initial_elderly_max_age_days = std::max(p.elderly_min_age_days, p.initial_elderly_max_age_days);
    p.pathway_bin_days = std::max(1, p.pathway_bin_days);
}

bool cli_arg_present(const std::map<std::string, std::string>& args, const std::vector<std::string>& aliases) {
    for (const auto& kv : args) {
        std::string key = lower(kv.first);
        for (const auto& alias : aliases) {
            if (key == lower(alias)) return true;
        }
    }
    return false;
}

void apply_scenario(Params& p, const std::string& scenario_raw, const std::map<std::string, std::string>& cli_args) {
    std::string scenario = lower(scenario_raw);

    // Interventions can be toggled independently.
    bool explicit_vacc = cli_arg_present(cli_args, {"vacc_on"});
    bool explicit_targeted = cli_arg_present(cli_args, {"targeted_vaccination"});
    bool explicit_stewardship = cli_arg_present(cli_args, {"stewardship_on", "antibiotic_stewardship_on"});
    bool explicit_lower_admission = cli_arg_present(cli_args, {"lower_admission_on", "reduced_admission_on", "lower_hospital_admission_on"});
    bool explicit_awareness = cli_arg_present(cli_args, {
        "awareness_on", "public_health_awareness_on", "awareness_campaign_on",
        "public_health_campaign_on", "campaign_on"
    });

    // Clean scenario defaults.
    if (!explicit_vacc) p.vacc_on = false;
    if (!explicit_targeted) p.targeted_vaccination = false;
    if (!explicit_stewardship) p.stewardship_on = false;
    if (!explicit_lower_admission) p.lower_admission_on = false;
    if (!explicit_awareness) p.awareness_on = false;

    if (scenario == "vaccine" || scenario == "vaccination" ||
        scenario == "enhanced_vaccination") {
        if (!explicit_vacc) p.vacc_on = true;
    } else if (scenario == "targeted_vaccination" || scenario == "spatial_targeted_vaccination") {
        if (!explicit_vacc) p.vacc_on = true;
        if (!explicit_targeted) p.targeted_vaccination = true;
    } else if (scenario == "stewardship" || scenario == "antibiotic_stewardship") {
        if (!explicit_stewardship) p.stewardship_on = true;    } else if (scenario == "lower_admission" || scenario == "reduced_admission" || scenario == "lower_hospital_admission") {
        if (!explicit_lower_admission) p.lower_admission_on = true;
    } else if (scenario == "awareness" || scenario == "public_health_awareness" ||
               scenario == "awareness_campaign" || scenario == "public_health_campaign" ||
               scenario == "campaign") {
        if (!explicit_awareness) p.awareness_on = true;
    } else if (scenario == "steward_vacc" || scenario == "stewardship_vaccination") {
        if (!explicit_vacc) p.vacc_on = true;
        if (!explicit_stewardship) p.stewardship_on = true;
    } else if (scenario == "combined") {
        if (!explicit_vacc) p.vacc_on = true;
        if (!explicit_stewardship) p.stewardship_on = true;
        if (!explicit_lower_admission) p.lower_admission_on = true;
        if (!explicit_awareness) p.awareness_on = true;
    }

    if (p.targeted_vaccination && !explicit_vacc) p.vacc_on = true;

    // No vaccination effects are applied when vacc_on=false. 
    // Set the effective scenario-specific coverage values to zero as a defensive safeguard.
    if (!p.vacc_on) {
        p.target_child_d1 = 0.0;
        p.target_child_d2 = 0.0;
        p.target_elderly = 0.0;
        p.target_ic = 0.0;
    }

    if (p.stewardship_on) {
        p.ABX_C *= p.stewardship_ABX_C_mult;
        p.ABX_H *= p.stewardship_ABX_H_mult;
        p.background_ABX_C *= p.stewardship_ABX_C_mult;
        p.background_ABX_H *= p.stewardship_ABX_H_mult;
        p.alpha_C *= p.stewardship_alpha_C_mult;
        p.alpha_H *= p.stewardship_alpha_H_mult;
    }
    if (p.lower_admission_on) {
        p.theta_CN *= p.lower_admission_theta_CN_mult;
        p.theta_CR *= p.lower_admission_theta_CR_mult;
    }
    if (p.awareness_on) {
        p.beta_CN *= p.awareness_beta_C_mult;
        p.beta_CR *= p.awareness_beta_C_mult;
    }

    p.ABX_C = clamp_prob(p.ABX_C); p.ABX_H = clamp_prob(p.ABX_H);
    p.background_ABX_C = clamp_prob(p.background_ABX_C);
    p.background_ABX_H = clamp_prob(p.background_ABX_H);
    p.alpha_C = clamp_prob(p.alpha_C); p.alpha_H = clamp_prob(p.alpha_H);
    p.theta_CN = clamp_prob(p.theta_CN); p.theta_CR = clamp_prob(p.theta_CR);
    finalise_vaccination_and_seasonality_params(p);
}

bool vaccination_programme_active(const Params& p) {
    return p.vacc_on;
}

// ---------------------- Input CSV Readers ----------------------

std::vector<int> real_city_populations() {
    return {
        9089736,  // London
        1183618, // Birmingham
        845189,  // Leeds
        589670,  // Manchester
        582493,  // Sheffield
        29407,   // Chichester
        21046,   // Truro
        20574,   // Ely
        16590,   // Ripon
        11145    // Wells
    };
}

std::vector<int> scaled_city_populations() {
    return {
        9090, // London
        1184, // Birmingham
        845,  // Leeds
        590,  // Manchester
        582,  // Sheffield
        294,  // Chichester
        210,  // Truro
        206,  // Ely
        166,  // Ripon
        111   // Wells
    };
}

std::vector<std::vector<int>> default_city_states_real() {
    // Initial compartment counts for the ten-city England model.
    // Each row sums to the actual population of the corresponding city unit.
    return {
        // S_C, S_H, E_CN, E_CR, E_HN, E_HR, I_CN, I_CR, I_HN, I_HR, H_CN, H_CR, R_C, R_H
        {8274759, 40999, 108997, 26999, 2000, 1000, 9000, 2000, 0, 0, 1000, 0, 617982, 5000}, // London: 9,089,736
        {1077652, 4998, 13995, 3999, 0, 0, 1000, 0, 0, 0, 0, 0, 80974, 1000},                // Birmingham: 1,183,618
        {769172, 4001, 10002, 3001, 0, 0, 1000, 0, 0, 0, 0, 0, 57013, 1000},                 // Leeds: 845,189
        {536700, 2998, 6996, 1999, 0, 0, 999, 0, 0, 0, 0, 0, 39978, 0},                     // Manchester: 589,670
        {529448, 3002, 7006, 2002, 0, 0, 1001, 0, 0, 0, 0, 0, 40034, 0},                    // Sheffield: 582,493
        {26706, 100, 400, 100, 0, 0, 100, 0, 0, 0, 0, 0, 2001, 0},                          // Chichester: 29,407
        {19042, 100, 301, 100, 0, 0, 100, 0, 0, 0, 0, 0, 1403, 0},                          // Truro: 21,046
        {18676, 100, 200, 100, 0, 0, 100, 0, 0, 0, 0, 0, 1398, 0},                          // Ely: 20,574
        {15091, 100, 200, 100, 0, 0, 0, 0, 0, 0, 0, 0, 1099, 0},                            // Ripon: 16,590
        {10141, 0, 101, 100, 0, 0, 0, 0, 0, 0, 0, 0, 803, 0}                                // Wells: 11,145
    };
}

std::vector<int> allocate_compartments_to_population(const std::vector<int>& source_counts, int target_population) {
    std::vector<int> out(N_COMP, 0);
    if (target_population <= 0) return out;

    long long source_total = 0;
    for (int v : source_counts) source_total += std::max(0, v);
    if (source_total <= 0) {
        out[S_C] = target_population;
        return out;
    }

    struct Remainder { int idx; double frac; };
    std::vector<Remainder> remainders;
    remainders.reserve(N_COMP);
    long long allocated = 0;

    for (int k = 0; k < N_COMP; ++k) {
        double exact = static_cast<double>(std::max(0, source_counts[k])) *
                       static_cast<double>(target_population) /
                       static_cast<double>(source_total);
        int floored = static_cast<int>(std::floor(exact));
        out[k] = floored;
        allocated += floored;
        remainders.push_back({k, exact - floored});
    }

    int remaining = target_population - static_cast<int>(allocated);
    std::sort(remainders.begin(), remainders.end(),
              [](const Remainder& a, const Remainder& b) {
                  if (a.frac == b.frac) return a.idx < b.idx;
                  return a.frac > b.frac;
              });
    for (int n = 0; n < remaining; ++n) {
        out[remainders[n % N_COMP].idx]++;
    }
    return out;
}

std::vector<std::vector<int>> default_city_states_scaled() {
    // Reduced-size initial conditions for exploratory runs.
    // City totals match the reduced population counts in scaled_city_populations() while preserving the initial compartment proportions used in the full model.
    std::vector<std::vector<int>> real_states = default_city_states_real();
    std::vector<int> targets = scaled_city_populations();
    std::vector<std::vector<int>> out = real_states;
    int n = std::min(static_cast<int>(real_states.size()), static_cast<int>(targets.size()));
    for (int i = 0; i < n; ++i) {
        out[i] = allocate_compartments_to_population(real_states[i], targets[i]);
    }
    return out;
}

std::vector<std::vector<int>> default_city_states(const std::string& population_mode) {
    std::string mode = lower(trim(population_mode));
    if (mode == "scaled" || mode == "reduced" || mode == "test") {
        return default_city_states_scaled();
    }
    return default_city_states_real();
}

std::vector<AgeComposition> default_age_comps(int n) {
    // Mutually exclusive age shares of the total city population.
    std::vector<AgeComposition> base = {
        {0.03580, 0.79810, 0.04000, 0.12610},   // London
        {0.04140, 0.78480, 0.04000, 0.13380},   // Birmingham
        {0.03530, 0.76910, 0.04000, 0.15560},   // Leeds
        {0.03800, 0.82170, 0.04000, 0.10030},   // Manchester
        {0.03360, 0.75810, 0.04000, 0.16830},   // Sheffield
        {0.02910, 0.67160, 0.04000, 0.25930},   // Chichester
        {0.03040, 0.68360, 0.04000, 0.24600},   // Truro
        {0.03460, 0.72050, 0.04000, 0.20490},   // Ely
        {0.03010, 0.68290, 0.04000, 0.24700},   // Ripon
        {0.03170, 0.68730, 0.04000, 0.24100},   // Wells
    };

    for (std::size_t i = 0; i < base.size(); ++i) {
        base[i] = normalise_age_composition(
            base[i], "default city " + std::to_string(i)
        );
    }

    if (n <= static_cast<int>(base.size())) {
        return std::vector<AgeComposition>(base.begin(), base.begin() + n);
    }

    base.resize(n);
    for (int i = 10; i < n; ++i) {
        base[i] = normalise_age_composition(
            {0.04, 0.80, 0.04, 0.12},
            "additional city " + std::to_string(i)
        );
    }
    return base;
}

std::vector<std::vector<double>> default_mobility(int n_cities) {
    // Default ten-city mobility matrix.
    // High-population rows allocate 0.82 to home, 0.03 to each other high-population city and 0.012 to each low-population city.
    // Low-population rows allocate 0.90 to home, 0.01 to each other low-population city and 0.012 to each high-population city.
    std::vector<std::vector<double>> W(n_cities, std::vector<double>(n_cities, 0.0));
    for (int i = 0; i < n_cities; ++i) {
        for (int j = 0; j < n_cities; ++j) {
            if (i < 5) {
                if (i == j) W[i][j] = 0.82;
                else if (j < 5) W[i][j] = 0.03;
                else W[i][j] = 0.012;
            } else {
                if (i == j) W[i][j] = 0.90;
                else if (j < 5) W[i][j] = 0.012;
                else W[i][j] = 0.01;
            }
        }
        double s = std::accumulate(W[i].begin(), W[i].end(), 0.0);
        if (s > 0.0) for (double& v : W[i]) v /= s;
    }
    return W;
}

std::vector<std::array<double, N_SES>> default_ses_dist(int n_cities) {
    std::vector<std::array<double, N_SES>> d = {
        normalise_array<N_SES>({0.1834, 0.3288, 0.2104, 0.1556, 0.1218}),   // London
        normalise_array<N_SES>({0.5639, 0.1701, 0.1450, 0.0587, 0.0623}),   // Birmingham
        normalise_array<N_SES>({0.2858, 0.1614, 0.1221, 0.1851, 0.2456}),   // Leeds
        normalise_array<N_SES>({0.6043, 0.1798, 0.1191, 0.0698, 0.0269}),   // Manchester
        normalise_array<N_SES>({0.3619, 0.1335, 0.1720, 0.1441, 0.1885}),   // Sheffield
        normalise_array<N_SES>({0.0000, 0.1641, 0.4245, 0.2712, 0.1402}),   // Chichester
        normalise_array<N_SES>({0.1017, 0.4047, 0.2696, 0.1973, 0.0266}),   // Truro
        normalise_array<N_SES>({0.0000, 0.0505, 0.2785, 0.3943, 0.2768}),   // Ely
        normalise_array<N_SES>({0.0587, 0.1320, 0.2622, 0.3445, 0.2027}),   // Ripon
        normalise_array<N_SES>({0.0860, 0.2118, 0.3856, 0.2178, 0.0988}),   // Wells
    };
    if (n_cities <= static_cast<int>(d.size())) return std::vector<std::array<double, N_SES>>(d.begin(), d.begin() + n_cities);
    d.resize(n_cities);
    for (int i = 10; i < n_cities; ++i) d[i] = normalise_array<N_SES>({0.20, 0.20, 0.20, 0.20, 0.20});
    return d;
}

std::vector<std::array<double, N_CATCH>> default_catchment_dist(int n_cities) {
    // Catchment 0 corresponds to the most deprived neighbourhood catchment; catchment 4 is least deprived.
    std::vector<std::array<double, N_CATCH>> d = {
        normalise_array<N_CATCH>({0.1834, 0.3288, 0.2104, 0.1556, 0.1218}),   // London
        normalise_array<N_CATCH>({0.5639, 0.1701, 0.1450, 0.0587, 0.0623}),   // Birmingham
        normalise_array<N_CATCH>({0.2858, 0.1614, 0.1221, 0.1851, 0.2456}),   // Leeds
        normalise_array<N_CATCH>({0.6043, 0.1798, 0.1191, 0.0698, 0.0269}),   // Manchester
        normalise_array<N_CATCH>({0.3619, 0.1335, 0.1720, 0.1441, 0.1885}),   // Sheffield
        normalise_array<N_CATCH>({0.0000, 0.1641, 0.4245, 0.2712, 0.1402}),   // Chichester
        normalise_array<N_CATCH>({0.1017, 0.4047, 0.2696, 0.1973, 0.0266}),   // Truro
        normalise_array<N_CATCH>({0.0000, 0.0505, 0.2785, 0.3943, 0.2768}),   // Ely
        normalise_array<N_CATCH>({0.0587, 0.1320, 0.2622, 0.3445, 0.2027}),   // Ripon
        normalise_array<N_CATCH>({0.0860, 0.2118, 0.3856, 0.2178, 0.0988}),   // Wells
    };
    if (n_cities <= static_cast<int>(d.size())) return std::vector<std::array<double, N_CATCH>>(d.begin(), d.begin() + n_cities);
    d.resize(n_cities);
    for (int i = 10; i < n_cities; ++i) d[i] = normalise_array<N_CATCH>({0.20, 0.20, 0.20, 0.20, 0.20});
    return d;
}

template <std::size_t N>
std::array<std::array<double, N>, N> default_mixing_matrix(double same_affinity) {
    std::array<std::array<double, N>, N> M{};
    same_affinity = clamp_prob(same_affinity);
    double off = (N > 1) ? (1.0 - same_affinity) / static_cast<double>(N - 1) : 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) M[i][j] = (i == j) ? same_affinity : off;
    }
    return M;
}

std::vector<std::vector<int>> read_city_states(const std::string& path, const Params& p) {
    if (path.empty()) return default_city_states(p.population_mode);
    std::ifstream in(path);
    if (!in) { std::cerr << "Warning: could not open city states file " << path << ". Using defaults.\n"; return default_city_states(p.population_mode); }
    std::vector<std::vector<int>> states;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto f = split_csv_line(line);
        if (f.size() < N_COMP) continue;
        if (lower(f[0]) == "city_id") continue;
        int start_col = static_cast<int>(f.size()) - N_COMP;
        bool ok = true;
        for (int i = 0; i < N_COMP; ++i) if (!looks_numeric(f[start_col + i])) ok = false;
        if (!ok) continue;
        std::vector<int> row(N_COMP, 0);
        for (int i = 0; i < N_COMP; ++i) row[i] = static_cast<int>(std::stod(f[start_col + i]));
        states.push_back(row);
    }
    if (states.empty()) return default_city_states(p.population_mode);

    return states;
}

std::vector<AgeComposition> read_age_comps(const std::string& path, int n_cities) {
    if (path.empty()) return default_age_comps(n_cities);

    std::ifstream in(path);
    if (!in) {
        std::cerr << "Warning: could not open age composition file "
                  << path << ". Using defaults.\n";
        return default_age_comps(n_cities);
    }

    std::vector<AgeComposition> comps = default_age_comps(n_cities);
    std::string line;
    int row_idx = 0;

    int idx_child = -1;
    int idx_general = -1;
    int idx_ic_total = -1;
    int idx_ic_conditional = -1;
    int idx_elderly = -1;

    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;

        auto f = split_csv_line(line);
        if (f.empty()) continue;

        std::string first = lower(f[0]);
        if (first == "city_id" || first == "city") {
            for (int i = 0; i < static_cast<int>(f.size()); ++i) {
                std::string h = lower(trim(f[i]));

                if (h == "prop_child" || h == "children_0_2" ||
                    h == "child_0_2" || h == "children (0-2)") {
                    idx_child = i;
                } else if (
                    h == "prop_general" || h == "general_2_64" ||
                    h == "general (2-64)" || h == "non_ic_2_64" ||
                    h == "non_immunocompromised_2_64"
                ) {
                    idx_general = i;
                } else if (
                    h == "prop_ic_total" || h == "prop_immunocompromised_total" ||
                    h == "immunocompromised_2_64" ||
                    h == "immunocompromised (2-64)" ||
                    h == "prop_immunocompromised"
                ) {
                    idx_ic_total = i;
                } else if (
                    h == "prop_ic_general" ||
                    h == "prop_ic_given_adult" ||
                    h == "p_immunocompromised_given_2_64" ||
                    h == "p(immunocompromised | age 2-64)"
                ) {
                    idx_ic_conditional = i;
                } else if (
                    h == "prop_elderly" || h == "elderly_65plus" ||
                    h == "elderly_65_plus" || h == "elderly (65+)"
                ) {
                    idx_elderly = i;
                }
            }
            continue;
        }

        if (row_idx >= n_cities) break;

        auto valid_numeric_index = [&](int idx) {
            return idx >= 0 &&
                   idx < static_cast<int>(f.size()) &&
                   looks_numeric(f[idx]);
        };

        bool read_row = false;
        AgeComposition c;

        // Four mutually exclusive population shares.
        if (valid_numeric_index(idx_child) &&
            valid_numeric_index(idx_general) &&
            valid_numeric_index(idx_ic_total) &&
            valid_numeric_index(idx_elderly)) {

            c.prop_child = std::stod(f[idx_child]);
            c.prop_general = std::stod(f[idx_general]);
            c.prop_immunocompromised = std::stod(f[idx_ic_total]);
            c.prop_elderly = std::stod(f[idx_elderly]);
            read_row = true;

        // Child share, elderly share and immunocompromised probability conditional on being aged 3-64.
        } else if (
            valid_numeric_index(idx_child) &&
            valid_numeric_index(idx_elderly) &&
            valid_numeric_index(idx_ic_conditional)
        ) {
            c.prop_child = std::stod(f[idx_child]);
            c.prop_elderly = std::stod(f[idx_elderly]);

            double adult_total = std::max(
                0.0, 1.0 - c.prop_child - c.prop_elderly
            );
            double conditional_ic = clamp_prob(
                std::stod(f[idx_ic_conditional])
            );

            c.prop_immunocompromised = adult_total * conditional_ic;
            c.prop_general = adult_total - c.prop_immunocompromised;
            read_row = true;

        } else {
            // If the final four numeric values sum approximately to 1, interpret them as child, general, IC, elderly.
            // Otherwise interpret the final three as child, elderly, conditional IC.
            std::vector<double> nums;
            for (const auto& cell : f) {
                if (looks_numeric(cell)) nums.push_back(std::stod(cell));
            }

            if (nums.size() >= 4) {
                double child = nums[nums.size() - 4];
                double general = nums[nums.size() - 3];
                double ic = nums[nums.size() - 2];
                double elderly = nums[nums.size() - 1];
                double total = child + general + ic + elderly;

                if (std::fabs(total - 1.0) <= 0.05) {
                    c = {child, general, ic, elderly};
                    read_row = true;
                }
            }

            if (!read_row && nums.size() >= 3) {
                double child = nums[nums.size() - 3];
                double elderly = nums[nums.size() - 2];
                double conditional_ic = clamp_prob(nums[nums.size() - 1]);
                double adult_total = std::max(0.0, 1.0 - child - elderly);

                c.prop_child = child;
                c.prop_general = adult_total * (1.0 - conditional_ic);
                c.prop_immunocompromised = adult_total * conditional_ic;
                c.prop_elderly = elderly;
                read_row = true;
            }
        }

        if (read_row) {
            comps[row_idx] = normalise_age_composition(
                c, "age-composition row " + std::to_string(row_idx)
            );
            row_idx++;
        }
    }

    if (row_idx == 0) {
        std::cerr << "Warning: no valid age-composition rows were read from "
                  << path << ". Using defaults.\n";
        return default_age_comps(n_cities);
    }

    if (row_idx < n_cities) {
        std::cerr << "Warning: only " << row_idx << " of " << n_cities
                  << " age-composition rows were read. Remaining cities use defaults.\n";
    }

    return comps;
}

std::vector<std::vector<double>> read_mobility(const std::string& path, int n_cities) {
    if (path.empty()) return default_mobility(n_cities);
    std::ifstream in(path);
    if (!in) { std::cerr << "Warning: could not open mobility file " << path << ". Using defaults.\n"; return default_mobility(n_cities); }
    std::vector<std::vector<double>> W;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto f = split_csv_line(line);
        if (f.size() < static_cast<size_t>(n_cities)) continue;
        if (lower(f[0]) == "city_id") continue;
        int start_col = static_cast<int>(f.size()) - n_cities;
        bool ok = true;
        for (int i = 0; i < n_cities; ++i) if (!looks_numeric(f[start_col + i])) ok = false;
        if (!ok) continue;
        std::vector<double> row(n_cities, 0.0);
        for (int i = 0; i < n_cities; ++i) row[i] = std::stod(f[start_col + i]);
        double s = std::accumulate(row.begin(), row.end(), 0.0);
        if (s > 0.0) for (auto& v : row) v /= s;
        W.push_back(row);
    }
    return static_cast<int>(W.size()) == n_cities ? W : default_mobility(n_cities);
}

template <std::size_t N>
std::vector<std::array<double, N>> read_distribution(const std::string& path, int n_cities,
                                                     const std::vector<std::array<double, N>>& defaults,
                                                     const std::string& label) {
    if (path.empty()) return defaults;
    std::ifstream in(path);
    if (!in) { std::cerr << "Warning: could not open " << label << " file " << path << ". Using defaults.\n"; return defaults; }
    std::vector<std::array<double, N>> out(n_cities);
    std::string line; int row_idx = 0;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto f = split_csv_line(line);
        if (f.size() < N) continue;
        if (lower(f[0]) == "city_id") continue;
        int start_col = static_cast<int>(f.size()) - static_cast<int>(N);
        bool ok = true;
        for (std::size_t k = 0; k < N; ++k) if (!looks_numeric(f[start_col + k])) ok = false;
        if (!ok) continue;
        if (row_idx >= n_cities) break;
        for (std::size_t k = 0; k < N; ++k) out[row_idx][k] = std::stod(f[start_col + k]);
        out[row_idx] = normalise_array<N>(out[row_idx]);
        row_idx++;
    }
    return row_idx == n_cities ? out : defaults;
}

template <std::size_t N>
std::array<std::array<double, N>, N> read_square_matrix(const std::string& path,
                                                       const std::array<std::array<double, N>, N>& defaults,
                                                       const std::string& label) {
    if (path.empty()) return defaults;
    std::ifstream in(path);
    if (!in) { std::cerr << "Warning: could not open " << label << " file " << path << ". Using defaults.\n"; return defaults; }
    std::array<std::array<double, N>, N> M{};
    std::string line; std::size_t row_idx = 0;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto f = split_csv_line(line);
        if (f.size() < N) continue;
        if (lower(f[0]) == "from" || lower(f[0]) == "ses" || lower(f[0]) == "catchment") continue;
        int start_col = static_cast<int>(f.size()) - static_cast<int>(N);
        bool ok = true;
        for (std::size_t k = 0; k < N; ++k) if (!looks_numeric(f[start_col + k])) ok = false;
        if (!ok) continue;
        if (row_idx >= N) break;
        for (std::size_t k = 0; k < N; ++k) M[row_idx][k] = std::stod(f[start_col + k]);
        M[row_idx] = normalise_array<N>(M[row_idx]);
        row_idx++;
    }
    return row_idx == N ? M : defaults;
}


// ---------------------- Agent Initialisation ----------------------

int sample_initial_age_days(int age_group, const Params& p) {
    if (age_group == 0) {
        std::uniform_int_distribution<int> dist(0, p.child_clinical_max_age_days - 1);
        return dist(rng);
    }
    if (age_group == 1) {
        std::uniform_int_distribution<int> dist(
            p.child_clinical_max_age_days, p.elderly_min_age_days - 1);
        return dist(rng);
    }
    std::uniform_int_distribution<int> dist(
        p.elderly_min_age_days, p.initial_elderly_max_age_days);
    return dist(rng);
}

void assign_age_and_ic(int& age_group, bool& immunocompromised, const AgeComposition& comp) {
    // Draw directly from four mutually exclusive city-level shares so that child + general adult + immunocompromised adult + elderly = 1.
    double u = unif(rng);

    double cut_child = comp.prop_child;
    double cut_general = cut_child + comp.prop_general;
    double cut_ic = cut_general + comp.prop_immunocompromised;

    if (u < cut_child) {
        age_group = 0;
        immunocompromised = false;
    } else if (u < cut_general) {
        age_group = 1;
        immunocompromised = false;
    } else if (u < cut_ic) {
        age_group = 1;
        immunocompromised = true;
    } else {
        age_group = 2;
        immunocompromised = false;
    }
}

template <std::size_t N, typename URNG>
int sample_from_distribution_rng(const std::array<double, N>& p, URNG& engine) {
    std::uniform_real_distribution<double> local_unif(0.0, 1.0);
    double u = local_unif(engine);
    double cum = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        cum += p[i];
        if (u <= cum) return static_cast<int>(i);
    }
    return static_cast<int>(N - 1);
}

template <std::size_t N>
int sample_from_distribution(const std::array<double, N>& p) {
    return sample_from_distribution_rng<N>(p, rng);
}

template <typename URNG>
void assign_coordinates_rng(int catchment, double& x, double& y, URNG& engine) {
    // Five-catchment embedding in a unit square.
    // Catchments are modelled as IMD-ranked neighbourhood catchments.
    // Coordinates are retained for spatial summaries.
    double cx[5] = {0.20, 0.80, 0.50, 0.20, 0.80};
    double cy[5] = {0.20, 0.20, 0.50, 0.80, 0.80};
    int z = std::max(0, std::min(N_CATCH - 1, catchment));
    std::uniform_real_distribution<double> jitter(-0.20, 0.20);
    x = std::min(1.0, std::max(0.0, cx[z] + jitter(engine)));
    y = std::min(1.0, std::max(0.0, cy[z] + jitter(engine)));
}

void assign_coordinates(int catchment, double& x, double& y) {
    assign_coordinates_rng(catchment, x, y, rng);
}

void vaccination_effects(const Agent& a, const Params& p,
                         double& VE_acq, double& VE_prog,
                         double& VE_hosp, double& VE_source) {
    VE_acq = VE_prog = VE_hosp = VE_source = 0.0;
    if (a.child_dose >= 2) {
        VE_acq = std::max(VE_acq, p.VE_child2_acq);
        VE_prog = std::max(VE_prog, p.VE_child2_prog);
        VE_hosp = std::max(VE_hosp, p.VE_child2_hosp);
        VE_source = std::max(VE_source, p.VE_child2_source);
    } else if (a.child_dose == 1) {
        VE_acq = std::max(VE_acq, p.VE_child1_acq);
        VE_prog = std::max(VE_prog, p.VE_child1_prog);
        VE_hosp = std::max(VE_hosp, p.VE_child1_hosp);
        VE_source = std::max(VE_source, p.VE_child1_source);
    }
    if (a.elderly_vacc) {
        VE_acq = std::max(VE_acq, p.VE_elderly_acq);
        VE_prog = std::max(VE_prog, p.VE_elderly_prog);
        VE_hosp = std::max(VE_hosp, p.VE_elderly_hosp);
        VE_source = std::max(VE_source, p.VE_elderly_source);
    }
    if (a.ic_booster) {
        VE_acq = std::max(VE_acq, p.VE_ic_boost_acq);
        VE_prog = std::max(VE_prog, p.VE_ic_boost_prog);
        VE_hosp = std::max(VE_hosp, p.VE_ic_boost_hosp);
        VE_source = std::max(VE_source, p.VE_ic_boost_source);
    }
    VE_acq = clamp_prob(VE_acq);
    VE_prog = clamp_prob(VE_prog);
    VE_hosp = clamp_prob(VE_hosp);
    VE_source = clamp_prob(VE_source);
}

std::vector<Agent> create_agents(const std::vector<std::vector<int>>& city_states,
                                 const std::vector<AgeComposition>& age_comps,
                                 const std::vector<std::array<double, N_SES>>& ses_dist,
                                 const std::vector<std::array<double, N_CATCH>>& catchment_dist,
                                 const Params& p) {
    std::vector<Agent> agents;
    long long total_agents_expected = 0;
    for (const auto& row : city_states) for (int n : row) total_agents_expected += std::max(0, n);
    if (total_agents_expected > 0 && total_agents_expected <= static_cast<long long>(std::numeric_limits<int>::max())) {
        double expected_birth_fraction =
            p.demography_on ? p.annual_birth_rate * (static_cast<double>(p.days) / 365.0) : 0.0;
        expected_birth_fraction = std::max(0.0, std::min(0.20, expected_birth_fraction * 1.25));
        std::size_t reserve_size = static_cast<std::size_t>(
            std::ceil(static_cast<double>(total_agents_expected) * (1.0 + expected_birth_fraction)));
        agents.reserve(reserve_size);
    }
    int agent_id = 0;
    for (std::size_t city_idx = 0; city_idx < city_states.size(); ++city_idx) {
        const AgeComposition& comp = age_comps[city_idx];
        for (int comp_idx = 0; comp_idx < N_COMP; ++comp_idx) {
            int n = city_states[city_idx][comp_idx];
            for (int i = 0; i < n; ++i) {
                int age_group; bool ic_flag;
                assign_age_and_ic(age_group, ic_flag, comp);
                int age_days = sample_initial_age_days(age_group, p);
                int ses = sample_from_distribution<N_SES>(ses_dist[city_idx]);
                int catchment = sample_from_distribution<N_CATCH>(catchment_dist[city_idx]);
                if (p.catchment_from_ses && N_CATCH == N_SES && unif(rng) < clamp_prob(p.catchment_ses_match)) {
                    catchment = ses;
                }
                double x = 0.0, y = 0.0; assign_coordinates(catchment, x, y);
                // Vaccination is assigned only after the complete synthetic population has been generated.
                // This keeps age, SES, catchment and compartment assignments identical between paired baseline and intervention runs.
                int child_dose = 0; bool elderly_vacc = false; bool ic_booster = false;
                agents.push_back({agent_id++, static_cast<int>(city_idx), static_cast<int>(city_idx), comp_idx,
                                  child_dose, elderly_vacc, ic_booster, age_group, ic_flag, age_days,
                                  ses, catchment, catchment, x, y,
                                  initial_acquisition_origin(comp_idx)});
            }
        }
    }
    return agents;
}

bool eligible_for_targeted_vaccination(const Agent& a, const Params& p);

void initialise_vaccination(std::vector<Agent>& agents, const Params& p, int vaccination_seed,
                            const std::vector<bool>& city_vacc_on) {
    if (!vaccination_programme_active(p) || !p.vacc_initialise_at_target) return;

    std::mt19937 vacc_rng(vaccination_seed);
    std::uniform_real_distribution<double> vacc_unif(0.0, 1.0);
    auto v_mult = ses_vacc_mults(p);

    for (auto& a : agents) {
        if (!a.alive) continue;
        if (!city_vacc_on.empty() && !city_vacc_on[a.home_city]) continue;
        if (!eligible_for_targeted_vaccination(a, p)) continue;

        double vm = v_mult[a.ses_quintile];
        double d1_target = clamp_prob(p.target_child_d1 * vm);
        double d2_target = std::min(d1_target, clamp_prob(p.target_child_d2 * vm));

        if (a.age_days < p.established_child_vacc_max_age_days) {
            // In an established programme, children aged 2-4 can retain protection acquired through the routine infant schedule.
            // Use one draw so dose-2 coverage is the requested marginal coverage, rather than target_d1 * target_d2.
            // Dose 2 always implies Dose 1.
            double u = vacc_unif(vacc_rng);
            if (a.age_days >= p.child_dose2_day && u < d2_target) a.child_dose = 2;
            else if (a.age_days >= p.child_dose1_day && u < d1_target) a.child_dose = 1;
        }

        if (a.age_group == 2 && vacc_unif(vacc_rng) < clamp_prob(p.target_elderly * vm)) {
            a.elderly_vacc = true;
        }
        if (a.age_group == 1 && a.immunocompromised &&
            vacc_unif(vacc_rng) < clamp_prob(p.target_ic * vm)) {
            a.ic_booster = true;
        }
    }
}

// ---------------------- Movement, Ageing and Vaccination ----------------------

void move_agents(std::vector<Agent>& agents, const std::vector<std::vector<double>>& W, const Params& p,
                 const std::vector<std::array<double, N_CATCH>>& catchment_dist) {
    int n_cities = static_cast<int>(W.size());
    for (auto& a : agents) {
        if (!a.alive) continue;
        if (!is_mobile_comp(a.compartment)) continue;
        if (a.current_city == a.home_city) {
            double total_travel = 0.0;
            for (int j = 0; j < n_cities; ++j) if (j != a.home_city) total_travel += W[a.home_city][j] * p.travel_prob;
            if (unif(rng) < total_travel) {
                double r = unif(rng) * total_travel; double c = 0.0;
                for (int j = 0; j < n_cities; ++j) {
                    if (j == a.home_city) continue;
                    c += W[a.home_city][j] * p.travel_prob;
                    if (r <= c) {
                        a.current_city = j;
                        a.current_catchment = sample_from_distribution<N_CATCH>(catchment_dist[j]);
                        assign_coordinates(a.current_catchment, a.x, a.y);
                        break;
                    }
                }
            }
        } else {
            if (unif(rng) < p.return_home_prob) {
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                assign_coordinates(a.current_catchment, a.x, a.y);
            }
        }
    }
}

void update_ages(std::vector<Agent>& agents,
                 const std::vector<AgeComposition>& age_comps,
                 const Params& p) {
    std::uniform_real_distribution<double> demog_unif(0.0, 1.0);
    for (auto& a : agents) {
        if (!a.alive) continue;
        a.age_days++;
        const AgeComposition& comp = age_comps[a.home_city];
        if (a.age_group == 0 && a.age_days >= p.child_clinical_max_age_days) {
            a.age_group = 1;
            a.immunocompromised = (
                demog_unif(demography_rng) < adult_immunocompromised_probability(comp)
            );
        } else if (a.age_group == 1 && a.age_days >= p.elderly_min_age_days) {
            a.age_group = 2;
            a.immunocompromised = false;
        }
    }
}

double annual_mortality_probability(const Agent& a, const Params& p) {
    int age_years = std::max(0, a.age_days / 365);
    if (age_years == 0) return p.mortality_q0;
    if (age_years <= 4) return p.mortality_q1_4;
    if (age_years <= 14) return p.mortality_q5_14;
    if (age_years <= 24) return p.mortality_q15_24;
    if (age_years <= 44) return p.mortality_q25_44;
    if (age_years <= 64) return p.mortality_q45_64;
    if (age_years <= 74) return p.mortality_q65_74;
    if (age_years <= 84) return p.mortality_q75_84;
    if (age_years <= 94) return p.mortality_q85_94;
    return p.mortality_q95plus;
}

double annual_probability_to_daily(double annual_probability) {
    annual_probability = clamp_prob(annual_probability);
    if (annual_probability <= 0.0) return 0.0;
    if (annual_probability >= 1.0) return 1.0;
    return clamp_prob(
        1.0 - std::pow(1.0 - annual_probability, 1.0 / 365.0)
    );
}

void apply_demography(
    std::vector<Agent>& agents,
    const Params& p,
    const std::vector<std::array<double, N_SES>>& ses_dist,
    const std::vector<std::array<double, N_CATCH>>& catchment_dist,
    std::vector<EventCounts>& events,
    int& next_agent_id) {

    if (!p.demography_on) return;

    const int n_cities = static_cast<int>(ses_dist.size());
    std::vector<int> home_population(n_cities, 0);
    for (const auto& a : agents) {
        if (a.alive && a.home_city >= 0 && a.home_city < n_cities) {
            home_population[a.home_city]++;
        }
    }

    std::uniform_real_distribution<double> demog_unif(0.0, 1.0);

    // All-cause mortality is age-dependent but independent of pneumococcal state.
    for (auto& a : agents) {
        if (!a.alive) continue;
        double p_death = annual_probability_to_daily(
            annual_mortality_probability(a, p)
        );
        if (demog_unif(demography_rng) < p_death) {
            a.alive = false;
            if (a.home_city >= 0 && a.home_city < n_cities) {
                events[a.home_city].deaths++;
            }
        }
    }

    const double p_birth = annual_probability_to_daily(p.annual_birth_rate);

    // Births are generated from the home-city resident population before that day's deaths, so temporary travel does not move births between cities.
    for (int city = 0; city < n_cities; ++city) {
        std::binomial_distribution<int> birth_draw(
            std::max(0, home_population[city]), p_birth
        );
        int births = birth_draw(demography_rng);
        events[city].births += births;

        for (int b = 0; b < births; ++b) {
            int ses = sample_from_distribution_rng<N_SES>(
                ses_dist[city], demography_rng
            );
            int catchment = sample_from_distribution_rng<N_CATCH>(
                catchment_dist[city], demography_rng
            );

            if (p.catchment_from_ses && N_CATCH == N_SES &&
                demog_unif(demography_rng) < clamp_prob(p.catchment_ses_match)) {
                catchment = ses;
            }

            double x = 0.0, y = 0.0;
            assign_coordinates_rng(catchment, x, y, demography_rng);

            Agent newborn;
            newborn.id = next_agent_id++;
            newborn.home_city = city;
            newborn.current_city = city;
            newborn.compartment = S_C;
            newborn.child_dose = 0;
            newborn.elderly_vacc = false;
            newborn.ic_booster = false;
            newborn.age_group = 0;
            newborn.immunocompromised = false;
            newborn.age_days = 0;
            newborn.ses_quintile = ses;
            newborn.home_catchment = catchment;
            newborn.current_catchment = catchment;
            newborn.x = x;
            newborn.y = y;
            newborn.acquisition_origin = ORIGIN_NONE;
            newborn.abx_days_remaining = 0;
            newborn.community_treatment_assessed = false;
            newborn.hospital_treatment_assessed = false;
            newborn.alive = true;
            agents.push_back(newborn);
        }
    }
}

bool eligible_for_targeted_vaccination(const Agent& a, const Params& p) {
    if (!p.targeted_vaccination) return true;
    if (p.priority_ses >= 0 && a.ses_quintile != p.priority_ses) return false;
    if (p.priority_catchment >= 0 && a.home_catchment != p.priority_catchment) return false;
    return true;
}

double cumulative_target_to_daily_probability(double target, int days) {
    target = clamp_prob(target);
    days = std::max(1, days);
    if (target <= 0.0) return 0.0;
    if (target >= 1.0) return 1.0;
    return clamp_prob(1.0 - std::pow(1.0 - target, 1.0 / static_cast<double>(days)));
}

void apply_vaccination(std::vector<Agent>& agents, const Params& p, int day,
                       const std::vector<bool>& city_vacc_on, std::vector<EventCounts>& events) {
    if (!vaccination_programme_active(p) || day < p.vacc_start_day) return;

    auto v_mult = ses_vacc_mults(p);
    const int CHILD_TO_ADULT = p.child_clinical_max_age_days;
    const int ADULT_TO_ELDERLY = p.elderly_min_age_days;

    // Two distinct interpretations are supported:
    // 1. vacc_initialise_at_target=true: target coverage is present at follow-up
    //    day 0; only newly eligible agents are vaccinated during follow-up.
    // 2. vacc_initialise_at_target=false: a new programme starts at vacc_start_day
    //    and catch-up uptake accumulates over vacc_rollout_days.
    const bool rollout_mode = !p.vacc_initialise_at_target;
    const bool within_rollout =
        rollout_mode &&
        day >= p.vacc_start_day &&
        day < p.vacc_start_day + p.vacc_rollout_days;

    for (auto& a : agents) {
        if (!a.alive) continue;
        if (!city_vacc_on.empty() && !city_vacc_on[a.home_city]) continue;
        if (!eligible_for_targeted_vaccination(a, p)) continue;

        EventCounts& ev = events[a.home_city];
        double vm = v_mult[a.ses_quintile];
        double d1_target = clamp_prob(p.target_child_d1 * vm);
        double d2_target = std::min(d1_target, clamp_prob(p.target_child_d2 * vm));
        double elderly_target = clamp_prob(p.target_elderly * vm);
        double ic_target = clamp_prob(p.target_ic * vm);

        if (within_rollout) {
            // Catch-up rollout.
            if (a.age_days < p.rollout_child_catchup_max_age_days &&
                a.age_days >= p.child_dose1_day && a.child_dose == 0) {
                double p_d1 = cumulative_target_to_daily_probability(
                    d1_target, p.vacc_rollout_days);
                if (unif(rng) < p_d1) {
                    a.child_dose = 1;
                    ev.vacc_child1++;
                }
            }

            if (a.age_days < p.rollout_child_catchup_max_age_days &&
                a.age_days >= p.child_dose2_day && a.child_dose == 1) {
                double conditional_d2 =
                    d1_target > 0.0 ? clamp_prob(d2_target / d1_target) : 0.0;
                double p_d2 = cumulative_target_to_daily_probability(
                    conditional_d2, p.vacc_rollout_days);
                if (unif(rng) < p_d2) {
                    a.child_dose = 2;
                    ev.vacc_child2++;
                }
            }

            if (a.age_group == 2 && !a.elderly_vacc) {
                double p_elderly = cumulative_target_to_daily_probability(
                    elderly_target, p.vacc_rollout_days);
                if (unif(rng) < p_elderly) {
                    a.elderly_vacc = true;
                    ev.vacc_elderly++;
                }
            }

            if (a.age_group == 1 && a.immunocompromised && !a.ic_booster) {
                double p_ic = cumulative_target_to_daily_probability(
                    ic_target, p.vacc_rollout_days);
                if (unif(rng) < p_ic) {
                    a.ic_booster = true;
                    ev.vacc_ic++;
                }
            }
            continue;
        }

        // Routine vaccination after a steady-state initialisation or after the catch-up rollout.
        // Newly eligible agents receive one opportunity at the relevant age/risk threshold.
        if (a.age_group == 0) {
            if (a.age_days == p.child_dose1_day && a.child_dose == 0 &&
                unif(rng) < d1_target) {
                a.child_dose = 1;
                ev.vacc_child1++;
            }
            if (a.age_days == p.child_dose2_day && a.child_dose == 1) {
                double conditional_d2 =
                    d1_target > 0.0 ? clamp_prob(d2_target / d1_target) : 0.0;
                if (unif(rng) < conditional_d2) {
                    a.child_dose = 2;
                    ev.vacc_child2++;
                }
            }
        }

        if (a.age_group == 2 && a.age_days == ADULT_TO_ELDERLY &&
            !a.elderly_vacc && unif(rng) < elderly_target) {
            a.elderly_vacc = true;
            ev.vacc_elderly++;
        }

        if (a.age_group == 1 && a.age_days == CHILD_TO_ADULT &&
            a.immunocompromised && !a.ic_booster && unif(rng) < ic_target) {
            a.ic_booster = true;
            ev.vacc_ic++;
        }
    }
}


// ---------------------- Force of Infection and State Updates ----------------------

double age_source_multiplier(const Agent& a, const Params& p) {
    if (a.age_days < p.preschool_max_age_days) return p.child_source_mult;
    if (a.age_days < p.school_max_age_days) return p.school_source_mult;
    if (a.age_group == 2) return p.elderly_source_mult;
    return p.adult_source_mult;
}

double age_recipient_multiplier(const Agent& a, const Params& p) {
    if (a.age_days < p.preschool_max_age_days) return p.child_recipient_mult;
    if (a.age_days < p.school_max_age_days) return p.school_recipient_mult;
    if (a.age_group == 2) return p.elderly_recipient_mult;
    return p.adult_recipient_mult;
}

double carriage_clearance_probability(const Agent& a, const Params& p, bool hospital) {
    double prob = p.carriage_clear_adult;
    if (a.age_days < p.preschool_max_age_days) prob = p.carriage_clear_child;
    else if (a.age_days < p.school_max_age_days) prob = p.carriage_clear_school;
    else if (a.age_group == 2) prob = p.carriage_clear_elderly;
    if (hospital) prob *= p.carriage_clear_hospital_mult;
    return clamp_prob(prob);
}

double seasonal_multiplier(int day, double amplitude, int peak_day, bool enabled) {
    if (!enabled || amplitude <= 0.0) return 1.0;
    const double pi = std::acos(-1.0);
    double phase = 2.0 * pi * (static_cast<double>(day - peak_day) / 365.0);
    return std::max(0.0, 1.0 + amplitude * std::cos(phase));
}

SourceDistribution build_community_source_distribution(
    const std::map<SourceGroupKey, double>& source_weights,
    int recipient_ses,
    int recipient_catchment,
    const std::array<std::array<double, N_SES>, N_SES>& sesMix,
    const std::array<std::array<double, N_CATCH>, N_CATCH>& catchMix) {

    SourceDistribution out;
    out.groups.reserve(source_weights.size());

    for (const auto& kv : source_weights) {
        const SourceGroupKey& key = kv.first;
        double contribution =
            kv.second *
            sesMix[recipient_ses][key.ses] *
            catchMix[recipient_catchment][key.current_catchment];

        if (contribution <= 0.0) continue;
        out.total_weight += contribution;
        out.groups.push_back({key, out.total_weight});
    }
    return out;
}

SourceDistribution build_hospital_source_distribution(
    const std::map<SourceGroupKey, double>& source_weights) {

    SourceDistribution out;
    out.groups.reserve(source_weights.size());
    for (const auto& kv : source_weights) {
        if (kv.second <= 0.0) continue;
        out.total_weight += kv.second;
        out.groups.push_back({kv.first, out.total_weight});
    }
    return out;
}

bool sample_source_group(
    const SourceDistribution& distribution,
    SourceGroupKey& sampled_source) {

    if (distribution.total_weight <= 0.0 || distribution.groups.empty()) {
        return false;
    }

    std::uniform_real_distribution<double> trace_unif(
        0.0, distribution.total_weight
    );
    double draw = trace_unif(trace_rng);

    auto it = std::lower_bound(
        distribution.groups.begin(),
        distribution.groups.end(),
        draw,
        [](const SourceContribution& entry, double value) {
            return entry.cumulative_weight < value;
        }
    );

    if (it == distribution.groups.end()) {
        it = distribution.groups.end() - 1;
    }
    sampled_source = it->key;
    return true;
}

void record_transmission_pathway(
    PathwayCounts* pathway_counts,
    const SourceDistribution& source_distribution,
    const Agent& recipient,
    int setting,
    int strain) {

    if (pathway_counts == nullptr) return;

    SourceGroupKey source;
    if (!sample_source_group(source_distribution, source)) return;

    PathwayKey key;
    key.setting = setting;
    key.strain = strain;
    key.source_origin = source.acquisition_origin;
    key.source_home_city = source.home_city;
    key.source_current_city = recipient.current_city;
    key.source_ses = source.ses;
    key.source_home_catchment = source.home_catchment;
    key.source_current_catchment = source.current_catchment;
    key.recipient_home_city = recipient.home_city;
    key.recipient_current_city = recipient.current_city;
    key.recipient_ses = recipient.ses_quintile;
    key.recipient_home_catchment = recipient.home_catchment;
    key.recipient_current_catchment = recipient.current_catchment;

    (*pathway_counts)[key]++;
}

ResistanceStratumKey make_resistance_stratum_key(
    const Agent& agent,
    int setting,
    int stage,
    int strain) {

    ResistanceStratumKey key;
    key.setting = setting;
    key.stage = stage;
    key.strain = strain;
    key.home_city = agent.home_city;
    key.current_city = agent.current_city;
    key.ses = agent.ses_quintile;
    key.home_catchment = agent.home_catchment;
    key.current_catchment = agent.current_catchment;
    return key;
}

void record_resistance_course_start(
    ResistanceCounts* resistance_counts,
    const Agent& agent,
    int setting,
    int stage,
    int strain,
    bool selected) {

    if (resistance_counts == nullptr) return;
    auto& value = (*resistance_counts)[
        make_resistance_stratum_key(agent, setting, stage, strain)
    ];
    value.antibiotic_course_starts++;
    if (selected) value.selection_events++;
}

void record_resistance_exposure_day(
    ResistanceCounts* resistance_counts,
    const Agent& agent,
    int setting,
    int stage,
    int strain) {

    if (resistance_counts == nullptr) return;
    auto& value = (*resistance_counts)[
        make_resistance_stratum_key(agent, setting, stage, strain)
    ];
    value.antibiotic_exposure_days++;
}

FOI calculate_foi(const std::vector<Agent>& agents, int n_cities, const Params& p,
                  const std::array<std::array<double, N_SES>, N_SES>& sesMix,
                  const std::array<std::array<double, N_CATCH>, N_CATCH>& catchMix,
                  int day) {
    FOI foi;
    foi.community.assign(
        n_cities,
        std::vector<std::vector<std::array<double, 2>>>(
            N_SES, std::vector<std::array<double, 2>>(
                N_CATCH, {0.0, 0.0}
            )
        )
    );
    foi.hospital.assign(n_cities, {0.0, 0.0});
    foi.community_sources.assign(
        n_cities,
        std::vector<std::vector<std::array<SourceDistribution, 2>>>(
            N_SES, std::vector<std::array<SourceDistribution, 2>>(N_CATCH)
        )
    );
    foi.hospital_sources.assign(n_cities, {});

    // Denominators are unweighted population counts. 
    // Infectious/colonised source terms retain the exact age/vaccination source weights already used by the model.
    // The new source maps only preserve the identity of the contributing stratum; they do not change the force-of-infection calculation.
    std::vector<std::vector<std::vector<int>>> n_comm(
        n_cities,
        std::vector<std::vector<int>>(
            N_SES, std::vector<int>(N_CATCH, 0)
        )
    );
    std::vector<std::vector<std::vector<double>>> n_CN(
        n_cities,
        std::vector<std::vector<double>>(
            N_SES, std::vector<double>(N_CATCH, 0.0)
        )
    );
    std::vector<std::vector<std::vector<double>>> n_CR(
        n_cities,
        std::vector<std::vector<double>>(
            N_SES, std::vector<double>(N_CATCH, 0.0)
        )
    );
    std::vector<int> n_hosp(n_cities, 0);
    std::vector<double> n_HN(n_cities, 0.0);
    std::vector<double> n_HR(n_cities, 0.0);

    std::vector<std::array<std::map<SourceGroupKey, double>, 2>>
        community_source_weights(n_cities);
    std::vector<std::array<std::map<SourceGroupKey, double>, 2>>
        hospital_source_weights(n_cities);

    for (const auto& a : agents) {
        if (!a.alive) continue;

        int city = a.current_city;
        if (city < 0 || city >= n_cities) continue;
        int s = std::max(0, std::min(N_SES - 1, a.ses_quintile));
        int z = std::max(0, std::min(N_CATCH - 1, a.current_catchment));

        double source_mult_base = age_source_multiplier(a, p);
        double source_VE_acq, source_VE_prog, source_VE_hosp, source_VE;
        vaccination_effects(
            a, p, source_VE_acq, source_VE_prog, source_VE_hosp, source_VE
        );
        double source_mult_N = source_mult_base * (1.0 - source_VE);
        double source_mult_R = source_mult_base *
            (1.0 - source_VE * p.vacc_resistant_effect_scale);

        SourceGroupKey source_key;
        source_key.home_city = a.home_city;
        source_key.ses = s;
        source_key.home_catchment =
            std::max(0, std::min(N_CATCH - 1, a.home_catchment));
        source_key.current_catchment = z;
        source_key.acquisition_origin = a.acquisition_origin;

        if (is_community_comp(a.compartment)) {
            n_comm[city][s][z]++;
            if (a.compartment == E_CN || a.compartment == I_CN) {
                n_CN[city][s][z] += source_mult_N;
                if (p.pathway_tracking_on) {
                    community_source_weights[city][0][source_key] += source_mult_N;
                }
            }
            if (a.compartment == E_CR || a.compartment == I_CR) {
                n_CR[city][s][z] += source_mult_R;
                if (p.pathway_tracking_on) {
                    community_source_weights[city][1][source_key] += source_mult_R;
                }
            }
        } else {
            n_hosp[city]++;
            if (a.compartment == E_HN || a.compartment == I_HN ||
                a.compartment == H_CN) {
                n_HN[city] += source_mult_N;
                if (p.pathway_tracking_on) {
                    hospital_source_weights[city][0][source_key] += source_mult_N;
                }
            }
            if (a.compartment == E_HR || a.compartment == I_HR ||
                a.compartment == H_CR) {
                n_HR[city] += source_mult_R;
                if (p.pathway_tracking_on) {
                    hospital_source_weights[city][1][source_key] += source_mult_R;
                }
            }
        }
    }

    double beta_season = seasonal_multiplier(
        day, p.seasonal_beta_amp, p.seasonal_peak_day, p.seasonality_on
    );
    double beta_CN_eff = p.beta_CN * beta_season;
    double beta_CR_eff = p.beta_CR * beta_season;
    double beta_HN_eff = p.beta_HN * beta_season;
    double beta_HR_eff = p.beta_HR * beta_season;

    for (int city = 0; city < n_cities; ++city) {
        for (int s = 0; s < N_SES; ++s) {
            for (int z = 0; z < N_CATCH; ++z) {
                double denom = 0.0, infN = 0.0, infR = 0.0;
                for (int r = 0; r < N_SES; ++r) {
                    for (int q = 0; q < N_CATCH; ++q) {
                        double w = sesMix[s][r] * catchMix[z][q];
                        denom += w * static_cast<double>(n_comm[city][r][q]);
                        infN += w * n_CN[city][r][q];
                        infR += w * n_CR[city][r][q];
                    }
                }

                if (p.pathway_tracking_on) {
                    foi.community_sources[city][s][z][0] =
                        build_community_source_distribution(
                            community_source_weights[city][0],
                            s, z, sesMix, catchMix
                        );
                    foi.community_sources[city][s][z][1] =
                        build_community_source_distribution(
                            community_source_weights[city][1],
                            s, z, sesMix, catchMix
                        );
                }

                double prevN = (denom > 0.0) ? infN / denom : 0.0;
                double prevR = (denom > 0.0) ? infR / denom : 0.0;

                foi.community[city][s][z][0] =
                    1.0 - std::exp(-beta_CN_eff * prevN);
                foi.community[city][s][z][1] =
                    1.0 - std::exp(-beta_CR_eff * prevR);
            }
        }

        if (p.pathway_tracking_on) {
            foi.hospital_sources[city][0] =
                build_hospital_source_distribution(
                    hospital_source_weights[city][0]
                );
            foi.hospital_sources[city][1] =
                build_hospital_source_distribution(
                    hospital_source_weights[city][1]
                );
        }

        if (n_hosp[city] > 0) {
            double prevN = n_HN[city] / static_cast<double>(n_hosp[city]);
            double prevR = n_HR[city] / static_cast<double>(n_hosp[city]);
            foi.hospital[city][0] =
                1.0 - std::exp(-beta_HN_eff * prevN);
            foi.hospital[city][1] =
                1.0 - std::exp(-beta_HR_eff * prevR);
        }
    }
    return foi;
}

double risk_multiplier_progression(const Agent& a, const Params& p) {
    double m = 1.0;
    if (a.age_group == 0) m *= p.prog_child_mult;
    if (a.age_group == 2) m *= p.prog_elderly_mult;
    if (a.age_group == 1 && a.immunocompromised) m *= p.prog_ic_mult;
    if (is_community_comp(a.compartment)) m *= ses_prog_mults(p)[a.ses_quintile];
    return m;
}

double risk_multiplier_hospitalisation(const Agent& a, const Params& p) {
    double m = 1.0;
    if (a.age_group == 0) m *= p.theta_child_mult;
    if (a.age_group == 2) m *= p.theta_elderly_mult;
    if (a.age_group == 1 && a.immunocompromised) m *= p.theta_ic_mult;
    if (a.compartment == I_CN || a.compartment == I_CR) m *= ses_theta_mults(p)[a.ses_quintile];
    return m;
}

double community_background_abx_start_prob(const Agent& a, const Params& p) {
    return clamp_prob(
        p.background_ABX_C * ses_abx_mults(p)[a.ses_quintile]
    );
}

double community_symptomatic_abx_prob(const Agent& a, const Params& p) {
    return clamp_prob(
        p.ABX_C * ses_abx_mults(p)[a.ses_quintile]
    );
}

double scale_probability_by_hazard_multiplier(double probability, double multiplier) {
    probability = clamp_prob(probability);
    multiplier = std::max(0.0, multiplier);
    if (probability <= 0.0 || multiplier <= 0.0) return 0.0;
    if (probability >= 1.0) return 1.0;
    return clamp_prob(1.0 - std::pow(1.0 - probability, multiplier));
}

void reset_antibiotic_episode_state(Agent& a) {
    a.abx_days_remaining = 0;
    a.community_treatment_assessed = false;
    a.hospital_treatment_assessed = false;
}

bool antibiotic_stratum_for_compartment(
    int comp,
    int& setting,
    int& stage,
    int& strain) {

    if (comp == E_CN) { setting = 0; stage = 0; strain = 0; return true; }
    if (comp == E_CR) { setting = 0; stage = 0; strain = 1; return true; }
    if (comp == E_HN) { setting = 1; stage = 0; strain = 0; return true; }
    if (comp == E_HR) { setting = 1; stage = 0; strain = 1; return true; }

    if (comp == I_CN) { setting = 0; stage = 1; strain = 0; return true; }
    if (comp == I_CR) { setting = 0; stage = 1; strain = 1; return true; }
    if (comp == I_HN || comp == H_CN) {
        setting = 1; stage = 1; strain = 0; return true;
    }
    if (comp == I_HR || comp == H_CR) {
        setting = 1; stage = 1; strain = 1; return true;
    }
    return false;
}

bool start_antibiotic_course(
    Agent& a,
    const Params& p,
    int setting,
    int stage,
    int strain,
    double start_probability,
    EventCounts& event_count,
    ResistanceCounts* resistance_counts,
    bool& selected) {

    selected = false;
    if (a.abx_days_remaining > 0) return false;
    if (unif(rng) >= clamp_prob(start_probability)) return false;

    const int course_days =
        (setting == 0) ? p.abx_course_days_C : p.abx_course_days_H;
    a.abx_days_remaining = std::max(1, course_days);

    if (setting == 0) event_count.abx_courses_C++;
    else event_count.abx_courses_H++;

    if (strain == 0) {
        const double alpha = (setting == 0) ? p.alpha_C : p.alpha_H;
        selected = (unif(rng) < clamp_prob(alpha));
    }

    record_resistance_course_start(
        resistance_counts, a, setting, stage, strain, selected
    );
    return true;
}

void record_antibiotic_exposure_day(
    const Agent& a,
    int setting,
    int stage,
    int strain,
    EventCounts& event_count,
    ResistanceCounts* resistance_counts) {

    if (setting == 0) event_count.abx_C++;
    else event_count.abx_H++;

    record_resistance_exposure_day(
        resistance_counts, a, setting, stage, strain
    );
}

void update_agents(std::vector<Agent>& agents, const FOI& foi, const Params& p,
                   std::vector<EventCounts>& events, int day,
                   PathwayCounts* pathway_counts = nullptr,
                   ResistanceCounts* resistance_counts = nullptr) {
    for (auto& a : agents) {
        if (!a.alive) continue;

        int city = a.current_city;
        int home = a.home_city;
        int s = std::max(0, std::min(N_SES - 1, a.ses_quintile));
        int z = std::max(0, std::min(N_CATCH - 1, a.current_catchment));
        int comp = a.compartment;

        double VE_acq, VE_prog, VE_hosp, VE_source;
        vaccination_effects(a, p, VE_acq, VE_prog, VE_hosp, VE_source);
        double acq_factor_N = 1.0 - VE_acq;
        double acq_factor_R = 1.0 - VE_acq * p.vacc_resistant_effect_scale;
        double prog_factor = 1.0 - VE_prog;
        double hosp_factor = 1.0 - VE_hosp;
        double prog_mult = risk_multiplier_progression(a, p);
        double theta_mult = risk_multiplier_hospitalisation(a, p);
        double recipient_mult = age_recipient_multiplier(a, p);
        double delta_season = seasonal_multiplier(
            day, p.seasonal_delta_amp, p.seasonal_peak_day, p.seasonality_on
        );
        double clear_C = carriage_clearance_probability(a, p, false);
        double clear_H = carriage_clearance_probability(a, p, true);

        // A course that was already active at the beginning of the day generates one antibiotic-exposed agent-day in the state/setting occupied at the beginning of the update.
        // New antibiotic courses started below are counted on their start day.
        // Within-host selection is evaluated only at course start.
        bool course_active_at_start = (a.abx_days_remaining > 0);
        bool new_course_started = false;
        bool exposure_day_counted = false;

        if (course_active_at_start) {
            int abx_setting = 0, abx_stage = 0, abx_strain = 0;
            if (antibiotic_stratum_for_compartment(
                    comp, abx_setting, abx_stage, abx_strain)) {
                record_antibiotic_exposure_day(
                    a, abx_setting, abx_stage, abx_strain,
                    events[city], resistance_counts
                );
                exposure_day_counted = true;
            }
        }

        if (comp == S_C) {
            if (unif(rng) < p.kappa) {
                a.compartment = S_H;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_admit++;
            } else {
                double lamN = scale_probability_by_hazard_multiplier(
                    foi.community[city][s][z][0],
                    recipient_mult * acq_factor_N
                );
                double lamR = scale_probability_by_hazard_multiplier(
                    foi.community[city][s][z][1],
                    recipient_mult * acq_factor_R
                );
                double total_lam = lamN + lamR;
                if (total_lam > 1.0) {
                    lamN /= total_lam;
                    lamR /= total_lam;
                }

                double u = unif(rng);
                if (u < lamN) {
                    record_transmission_pathway(
                        pathway_counts,
                        foi.community_sources[city][s][z][0],
                        a, 0, 0
                    );
                    reset_antibiotic_episode_state(a);
                    a.compartment = E_CN;
                    a.acquisition_origin = ORIGIN_COMMUNITY;
                    events[city].acq_CN++;
                } else if (u < lamN + lamR) {
                    record_transmission_pathway(
                        pathway_counts,
                        foi.community_sources[city][s][z][1],
                        a, 0, 1
                    );
                    reset_antibiotic_episode_state(a);
                    a.compartment = E_CR;
                    a.acquisition_origin = ORIGIN_COMMUNITY;
                    events[city].acq_CR++;
                }
            }
        } else if (comp == S_H) {
            if (unif(rng) < p.gamma) {
                a.compartment = S_C;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_discharge++;
            } else {
                double lamN = scale_probability_by_hazard_multiplier(
                    foi.hospital[city][0], recipient_mult * acq_factor_N
                );
                double lamR = scale_probability_by_hazard_multiplier(
                    foi.hospital[city][1], recipient_mult * acq_factor_R
                );
                double total_lam = lamN + lamR;
                if (total_lam > 1.0) {
                    lamN /= total_lam;
                    lamR /= total_lam;
                }

                double u = unif(rng);
                if (u < lamN) {
                    record_transmission_pathway(
                        pathway_counts, foi.hospital_sources[city][0],
                        a, 1, 0
                    );
                    reset_antibiotic_episode_state(a);
                    a.compartment = E_HN;
                    a.acquisition_origin = ORIGIN_HOSPITAL;
                    events[city].acq_HN++;
                } else if (u < lamN + lamR) {
                    record_transmission_pathway(
                        pathway_counts, foi.hospital_sources[city][1],
                        a, 1, 1
                    );
                    reset_antibiotic_episode_state(a);
                    a.compartment = E_HR;
                    a.acquisition_origin = ORIGIN_HOSPITAL;
                    events[city].acq_HR++;
                }
            }
        } else if (comp == E_CN) {
            if (unif(rng) < p.kappa) {
                a.compartment = E_HN;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_admit++;
            } else {
                bool selected = false;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 0, 0, 0,
                        community_background_abx_start_prob(a, p),
                        events[city], resistance_counts, selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 0, 0, 0, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }

                if (selected) {
                    a.compartment = E_CR;
                    events[city].selected_C++;
                } else {
                    double p_prog = clamp_prob(
                        p.delta_CN * delta_season * prog_mult * prog_factor
                    );
                    double p_clear = scale_probability_by_hazard_multiplier(
                        clear_C,
                        a.abx_days_remaining > 0
                            ? p.abx_carriage_clear_mult_N
                            : 1.0
                    );
                    double total = p_prog + p_clear;
                    if (total > 1.0) {
                        p_prog /= total;
                        p_clear /= total;
                    }
                    double u = unif(rng);
                    if (u < p_prog) {
                        a.compartment = I_CN;
                        events[city].prog_CN++;
                    } else if (u < p_prog + p_clear) {
                        a.compartment =
                            p.carriage_clear_to_recovered ? R_C : S_C;
                        a.acquisition_origin = ORIGIN_NONE;
                        reset_antibiotic_episode_state(a);
                        events[city].clear_CN++;
                    }
                }
            }
        } else if (comp == E_CR) {
            if (unif(rng) < p.kappa) {
                a.compartment = E_HR;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_admit++;
            } else {
                bool dummy_selected = false;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 0, 0, 1,
                        community_background_abx_start_prob(a, p),
                        events[city], resistance_counts, dummy_selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 0, 0, 1, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }

                double p_prog = clamp_prob(
                    p.delta_CR * delta_season * prog_mult * prog_factor
                );
                double p_clear = scale_probability_by_hazard_multiplier(
                    clear_C,
                    a.abx_days_remaining > 0
                        ? p.abx_carriage_clear_mult_R
                        : 1.0
                );
                double total = p_prog + p_clear;
                if (total > 1.0) {
                    p_prog /= total;
                    p_clear /= total;
                }
                double u = unif(rng);
                if (u < p_prog) {
                    a.compartment = I_CR;
                    events[city].prog_CR++;
                } else if (u < p_prog + p_clear) {
                    a.compartment =
                        p.carriage_clear_to_recovered ? R_C : S_C;
                    a.acquisition_origin = ORIGIN_NONE;
                    reset_antibiotic_episode_state(a);
                    events[city].clear_CR++;
                }
            }
        } else if (comp == E_HN) {
            if (unif(rng) < p.gamma) {
                a.compartment = E_CN;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_discharge++;
            } else {
                bool selected = false;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 1, 0, 0, p.background_ABX_H,
                        events[city], resistance_counts, selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 0, 0, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }

                if (selected) {
                    a.compartment = E_HR;
                    events[city].selected_H++;
                } else {
                    double p_prog = clamp_prob(
                        p.delta_HN * delta_season * prog_mult * prog_factor
                    );
                    double p_clear = scale_probability_by_hazard_multiplier(
                        clear_H,
                        a.abx_days_remaining > 0
                            ? p.abx_carriage_clear_mult_N
                            : 1.0
                    );
                    double total = p_prog + p_clear;
                    if (total > 1.0) {
                        p_prog /= total;
                        p_clear /= total;
                    }
                    double u = unif(rng);
                    if (u < p_prog) {
                        a.compartment = I_HN;
                        events[city].prog_HN++;
                    } else if (u < p_prog + p_clear) {
                        a.compartment =
                            p.carriage_clear_to_recovered ? R_H : S_H;
                        a.acquisition_origin = ORIGIN_NONE;
                        reset_antibiotic_episode_state(a);
                        events[city].clear_HN++;
                    }
                }
            }
        } else if (comp == E_HR) {
            if (unif(rng) < p.gamma) {
                a.compartment = E_CR;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_discharge++;
            } else {
                bool dummy_selected = false;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 1, 0, 1, p.background_ABX_H,
                        events[city], resistance_counts, dummy_selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 0, 1, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }

                double p_prog = clamp_prob(
                    p.delta_HR * delta_season * prog_mult * prog_factor
                );
                double p_clear = scale_probability_by_hazard_multiplier(
                    clear_H,
                    a.abx_days_remaining > 0
                        ? p.abx_carriage_clear_mult_R
                        : 1.0
                );
                double total = p_prog + p_clear;
                if (total > 1.0) {
                    p_prog /= total;
                    p_clear /= total;
                }
                double u = unif(rng);
                if (u < p_prog) {
                    a.compartment = I_HR;
                    events[city].prog_HR++;
                } else if (u < p_prog + p_clear) {
                    a.compartment =
                        p.carriage_clear_to_recovered ? R_H : S_H;
                    a.acquisition_origin = ORIGIN_NONE;
                    reset_antibiotic_episode_state(a);
                    events[city].clear_HR++;
                }
            }
        } else if (comp == I_CN) {
            bool selected = false;
            if (!a.community_treatment_assessed) {
                a.community_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 0, 1, 0,
                        community_symptomatic_abx_prob(a, p),
                        events[city], resistance_counts, selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 0, 1, 0, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (selected) {
                a.compartment = I_CR;
                events[city].selected_C++;
            } else if (unif(rng) <
                       clamp_prob(p.theta_CN * theta_mult * hosp_factor)) {
                a.compartment = H_CN;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].hosp_CN++;
            } else if (unif(rng) < p.rho_CN) {
                a.compartment = R_C;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_C++;
            }
        } else if (comp == I_CR) {
            if (!a.community_treatment_assessed) {
                a.community_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool dummy_selected = false;
                    bool started = start_antibiotic_course(
                        a, p, 0, 1, 1,
                        community_symptomatic_abx_prob(a, p),
                        events[city], resistance_counts, dummy_selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 0, 1, 1, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (unif(rng) <
                clamp_prob(p.theta_CR * theta_mult * hosp_factor)) {
                a.compartment = H_CR;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].hosp_CR++;
            } else if (unif(rng) < p.rho_CR) {
                a.compartment = R_C;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_C++;
            }
        } else if (comp == I_HN) {
            bool selected = false;
            if (!a.hospital_treatment_assessed) {
                a.hospital_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 1, 1, 0, p.ABX_H,
                        events[city], resistance_counts, selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 1, 0, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (selected) {
                a.compartment = I_HR;
                events[city].selected_H++;
            } else if (unif(rng) < p.rho_HN) {
                a.compartment = R_H;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_H++;
            }
        } else if (comp == I_HR) {
            if (!a.hospital_treatment_assessed) {
                a.hospital_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool dummy_selected = false;
                    bool started = start_antibiotic_course(
                        a, p, 1, 1, 1, p.ABX_H,
                        events[city], resistance_counts, dummy_selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 1, 1, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (unif(rng) < p.rho_HR) {
                a.compartment = R_H;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_H++;
            }
        } else if (comp == H_CN) {
            bool selected = false;
            if (!a.hospital_treatment_assessed) {
                a.hospital_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool started = start_antibiotic_course(
                        a, p, 1, 1, 0, p.ABX_H,
                        events[city], resistance_counts, selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 1, 0, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (selected) {
                a.compartment = H_CR;
                events[city].selected_H++;
            } else if (unif(rng) < p.rho_CHN) {
                a.compartment = R_H;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_H++;
            }
        } else if (comp == H_CR) {
            if (!a.hospital_treatment_assessed) {
                a.hospital_treatment_assessed = true;
                if (a.abx_days_remaining <= 0) {
                    bool dummy_selected = false;
                    bool started = start_antibiotic_course(
                        a, p, 1, 1, 1, p.ABX_H,
                        events[city], resistance_counts, dummy_selected
                    );
                    new_course_started = new_course_started || started;
                    if (started && !exposure_day_counted) {
                        record_antibiotic_exposure_day(
                            a, 1, 1, 1, events[city], resistance_counts
                        );
                        exposure_day_counted = true;
                    }
                }
            }

            if (unif(rng) < p.rho_CHR) {
                a.compartment = R_H;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
                events[city].recov_H++;
            }
        } else if (comp == R_C) {
            if (unif(rng) < p.kappa) {
                a.compartment = R_H;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_admit++;
            } else if (unif(rng) < p.omega) {
                a.compartment = S_C;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
            }
        } else if (comp == R_H) {
            if (unif(rng) < p.gamma) {
                a.compartment = R_C;
                a.current_city = a.home_city;
                a.current_catchment = a.home_catchment;
                events[home].nonpneu_discharge++;
            } else if (unif(rng) < p.omega) {
                a.compartment = S_H;
                a.acquisition_origin = ORIGIN_NONE;
                reset_antibiotic_episode_state(a);
            }
        }

        // The current day consumes one day of any course that was active at the start of the day or initiated during this update.
        // Course state may have been reset above if carriage/infection cleared or recovered.
        if ((course_active_at_start || new_course_started) &&
            a.abx_days_remaining > 0) {
            a.abx_days_remaining--;
        }
    }
}


// ---------------------- Counting Outputs ----------------------

std::vector<std::vector<int>> count_agents(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<int>> counts(n_cities, std::vector<int>(N_COMP, 0));
    for (const auto& a : agents) {
        if (!a.alive) continue;
        if (a.current_city >= 0 && a.current_city < n_cities &&
            a.compartment >= 0 && a.compartment < N_COMP) {
            counts[a.current_city][a.compartment]++;
        }
    }
    return counts;
}

int age_index(const Agent& a) { if (a.age_group == 0) return 0; if (a.age_group == 2) return 3; return a.immunocompromised ? 2 : 1; }

std::vector<std::vector<std::vector<int>>> count_by_city_and_age(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<std::vector<int>>> counts(n_cities, std::vector<std::vector<int>>(4, std::vector<int>(N_COMP, 0)));
    for (const auto& a : agents) {
        if (!a.alive) continue;
        int c = a.current_city;
        if (c >= 0 && c < n_cities) {
            counts[c][age_index(a)][a.compartment]++;
        }
    }
    return counts;
}

std::vector<std::vector<std::vector<long long>>> count_vaccination_coverage(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<std::vector<long long>>> cov(n_cities, std::vector<std::vector<long long>>(4, std::vector<long long>(6, 0)));
    for (const auto& a : agents) {
        if (!a.alive) continue;
        int c = a.home_city; if (c < 0 || c >= n_cities) continue;
        auto& s = cov[c][age_index(a)]; s[0]++;
        if (a.child_dose == 0) s[1]++; else if (a.child_dose == 1) s[2]++; else if (a.child_dose >= 2) s[3]++;
        if (a.elderly_vacc) s[4]++;
        if (a.ic_booster) s[5]++;
    }
    return cov;
}

std::vector<std::vector<int>> count_mixing(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<int>> mix(n_cities, std::vector<int>(n_cities, 0));
    for (const auto& a : agents) {
        if (!a.alive) continue;
        if (a.home_city >= 0 && a.home_city < n_cities &&
            a.current_city >= 0 && a.current_city < n_cities) {
            mix[a.home_city][a.current_city]++;
        }
    }
    return mix;
}

std::vector<std::vector<std::array<int, N_COMM>>> count_by_city_ses(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<std::array<int, N_COMM>>> out(n_cities, std::vector<std::array<int, N_COMM>>(N_SES));
    for (auto& city : out) for (auto& row : city) row.fill(0);
    for (const auto& a : agents) {
        if (!a.alive) continue;
        if (!is_community_comp(a.compartment)) continue;
        int c = a.current_city; int s = a.ses_quintile;
        if (c < 0 || c >= n_cities || s < 0 || s >= N_SES) continue;
        for (int k = 0; k < N_COMM; ++k) if (a.compartment == COMM_COMPS[k]) out[c][s][k]++;
    }
    return out;
}

std::vector<std::vector<std::array<int, N_COMM>>> count_by_city_catchment(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<std::array<int, N_COMM>>> out(n_cities, std::vector<std::array<int, N_COMM>>(N_CATCH));
    for (auto& city : out) for (auto& row : city) row.fill(0);
    for (const auto& a : agents) {
        if (!a.alive) continue;
        if (!is_community_comp(a.compartment)) continue;
        int c = a.current_city; int z = a.current_catchment;
        if (c < 0 || c >= n_cities || z < 0 || z >= N_CATCH) continue;
        for (int k = 0; k < N_COMM; ++k) if (a.compartment == COMM_COMPS[k]) out[c][z][k]++;
    }
    return out;
}

std::vector<std::vector<std::vector<std::array<int, N_COMM>>>> count_by_city_ses_catchment(const std::vector<Agent>& agents, int n_cities) {
    std::vector<std::vector<std::vector<std::array<int, N_COMM>>>> out(n_cities, std::vector<std::vector<std::array<int, N_COMM>>>(N_SES, std::vector<std::array<int, N_COMM>>(N_CATCH)));
    for (auto& city : out) for (auto& ses : city) for (auto& row : ses) row.fill(0);
    for (const auto& a : agents) {
        if (!a.alive) continue;
        if (!is_community_comp(a.compartment)) continue;
        int c = a.current_city; int s = a.ses_quintile; int z = a.current_catchment;
        if (c < 0 || c >= n_cities || s < 0 || s >= N_SES || z < 0 || z >= N_CATCH) continue;
        for (int k = 0; k < N_COMM; ++k) if (a.compartment == COMM_COMPS[k]) out[c][s][z][k]++;
    }
    return out;
}


struct OriginCounts {
    int true_ha_colonised_in_hospital = 0;
    int true_ha_infected_in_hospital = 0;
    int hospital_attributable_colonised_all_settings = 0;
    int hospital_attributable_infected_all_settings = 0;
    int imported_community_colonised_in_hospital = 0;
    int imported_community_infected_in_hospital = 0;
};

bool is_colonised_compartment(int c) {
    return c == E_CN || c == E_CR || c == E_HN || c == E_HR;
}

bool is_infected_compartment(int c) {
    return c == I_CN || c == I_CR || c == I_HN || c == I_HR ||
           c == H_CN || c == H_CR;
}

std::vector<OriginCounts> count_acquisition_origins(const std::vector<Agent>& agents,
                                                     int n_cities) {
    std::vector<OriginCounts> out(n_cities);
    for (const auto& a : agents) {
        if (!a.alive) continue;
        int city = a.current_city;
        if (city < 0 || city >= n_cities) continue;

        const bool colonised = is_colonised_compartment(a.compartment);
        const bool infected = is_infected_compartment(a.compartment);
        const bool in_hospital = !is_community_comp(a.compartment);

        if (a.acquisition_origin == ORIGIN_HOSPITAL) {
            if (colonised) out[city].hospital_attributable_colonised_all_settings++;
            if (infected) out[city].hospital_attributable_infected_all_settings++;
            if (in_hospital && colonised) out[city].true_ha_colonised_in_hospital++;
            if (in_hospital && infected) out[city].true_ha_infected_in_hospital++;
        } else if (a.acquisition_origin == ORIGIN_COMMUNITY && in_hospital) {
            if (colonised) out[city].imported_community_colonised_in_hospital++;
            if (infected) out[city].imported_community_infected_in_hospital++;
        }
    }
    return out;
}


// ---------------------- Output Helpers ----------------------

void write_state_header(std::ofstream& out) { out << "scenario,run,day,city"; for (const auto& s : COMP_NAMES) out << "," << s; out << "\n"; }
void write_event_header(std::ofstream& out) {
    out << "scenario,run,day,city,acq_CN,acq_CR,acq_HN,acq_HR,prog_CN,prog_CR,prog_HN,prog_HR,"
        << "hosp_CN,hosp_CR,recov_C,recov_H,selected_C,selected_H,"
        << "abx_C,abx_H,abx_courses_C,abx_courses_H,nonpneu_admit,nonpneu_discharge,"
        << "clear_CN,clear_CR,clear_HN,clear_HR,"
        << "vacc_child1,vacc_child2,vacc_elderly,vacc_ic,births,deaths,"
        << "severe_nonres_events,severe_res_events\n";
}
void write_age_header(std::ofstream& out) { out << "scenario,run,day,city,age_group"; for (const auto& s : COMP_NAMES) out << "," << s; out << "\n"; }
void write_cov_header(std::ofstream& out) { out << "scenario,run,day,city,age_group,total,child_dose0,child_dose1,child_dose2,elderly_vacc,ic_booster\n"; }
void write_mix_header(std::ofstream& out) { out << "scenario,run,day,home_city,current_city,count\n"; }
void write_ses_header(std::ofstream& out) { out << "scenario,run,day,city,ses_quintile"; for (const auto& s : COMM_NAMES) out << "," << s; out << "\n"; }
void write_catchment_header(std::ofstream& out) { out << "scenario,run,day,city,catchment"; for (const auto& s : COMM_NAMES) out << "," << s; out << "\n"; }
void write_ses_catchment_header(std::ofstream& out) { out << "scenario,run,day,city,ses_quintile,catchment"; for (const auto& s : COMM_NAMES) out << "," << s; out << "\n"; }
void write_metrics_header(std::ofstream& out) {
    out << "scenario,run,day,city,total_pop,community_pop,hospital_pop,"
        << "nonres_infected,res_infected,resistance_prop_infected,"
        << "nonres_colonised,res_colonised,resistance_prop_colonised,"
        << "resistance_prev_total,community_res_prev,hospital_res_prop,"
        << "hospital_acquired_colonised,hospital_acquired_infected,community_acquired_hospitalised,"
        << "hospital_acquired_colonisation_prev,hospital_acquired_disease_prev,"
        << "hospital_attributable_colonised_all_settings,hospital_attributable_infected_all_settings,"
        << "imported_community_colonised_in_hospital,imported_community_infected_in_hospital,"
        << "abx_C,abx_H,abx_courses_C,abx_courses_H,selected_C,selected_H,"
        << "cum_severe_nonres_events,cum_severe_res_events\n";
}

void write_pathway_header(std::ofstream& out) {
    out << "scenario,run,window_start_day,window_end_day,setting,strain,"
        << "source_origin,source_home_city,source_current_city,source_ses_quintile,"
        << "source_home_catchment,source_current_catchment,"
        << "recipient_home_city,recipient_current_city,recipient_ses_quintile,"
        << "recipient_home_catchment,recipient_current_catchment,count\n";
}

void write_resistance_strata_header(std::ofstream& out) {
    out << "scenario,run,window_start_day,window_end_day,setting,stage,strain,"
        << "home_city,current_city,ses_quintile,home_catchment,current_catchment,"
        << "antibiotic_course_starts,antibiotic_exposure_days,selection_events\n";
}

std::string setting_label(int setting) {
    return setting == 0 ? "community" : "hospital";
}

std::string strain_label(int strain) {
    return strain == 0 ? "non_resistant" : "resistant";
}

std::string origin_label(int origin) {
    if (origin == ORIGIN_COMMUNITY) return "community";
    if (origin == ORIGIN_HOSPITAL) return "hospital";
    return "none";
}

std::string stage_label(int stage) {
    return stage == 0 ? "colonised_exposed" : "symptomatic";
}

void write_pathway_window(
    std::ofstream& out,
    const std::string& scenario,
    int run,
    int window_start_day,
    int window_end_day,
    const PathwayCounts& counts) {

    for (const auto& kv : counts) {
        const PathwayKey& k = kv.first;
        out << scenario << "," << run << ","
            << window_start_day << "," << window_end_day << ","
            << setting_label(k.setting) << ","
            << strain_label(k.strain) << ","
            << origin_label(k.source_origin) << ","
            << k.source_home_city << "," << k.source_current_city << ","
            << (k.source_ses + 1) << ","
            << (k.source_home_catchment + 1) << ","
            << (k.source_current_catchment + 1) << ","
            << k.recipient_home_city << "," << k.recipient_current_city << ","
            << (k.recipient_ses + 1) << ","
            << (k.recipient_home_catchment + 1) << ","
            << (k.recipient_current_catchment + 1) << ","
            << kv.second << "\n";
    }
}

void write_resistance_strata_window(
    std::ofstream& out,
    const std::string& scenario,
    int run,
    int window_start_day,
    int window_end_day,
    const ResistanceCounts& counts) {

    for (const auto& kv : counts) {
        const ResistanceStratumKey& k = kv.first;
        out << scenario << "," << run << ","
            << window_start_day << "," << window_end_day << ","
            << setting_label(k.setting) << ","
            << stage_label(k.stage) << ","
            << strain_label(k.strain) << ","
            << k.home_city << "," << k.current_city << ","
            << (k.ses + 1) << ","
            << (k.home_catchment + 1) << ","
            << (k.current_catchment + 1) << ","
            << kv.second.antibiotic_course_starts << ","
            << kv.second.antibiotic_exposure_days << ","
            << kv.second.selection_events << "\n";
    }
}

void write_event_row(std::ofstream& events_file, const std::string& scenario, int run, int day, int city, const EventCounts& e) {
    events_file << scenario << "," << run << "," << day << "," << city << ","
        << e.acq_CN << "," << e.acq_CR << "," << e.acq_HN << "," << e.acq_HR << ","
        << e.prog_CN << "," << e.prog_CR << "," << e.prog_HN << "," << e.prog_HR << ","
        << e.hosp_CN << "," << e.hosp_CR << "," << e.recov_C << "," << e.recov_H << ","
        << e.selected_C << "," << e.selected_H << ","
        << e.abx_C << "," << e.abx_H << ","
        << e.abx_courses_C << "," << e.abx_courses_H << ","
        << e.nonpneu_admit << "," << e.nonpneu_discharge << ","
        << e.clear_CN << "," << e.clear_CR << "," << e.clear_HN << "," << e.clear_HR << ","
        << e.vacc_child1 << "," << e.vacc_child2 << "," << e.vacc_elderly << "," << e.vacc_ic << ","
        << e.births << "," << e.deaths << ","
        << (e.hosp_CN + e.prog_HN) << "," << (e.hosp_CR + e.prog_HR) << "\n";
}

void write_metric_row(std::ofstream& metrics_file, const std::string& scenario, int run, int day, int city,
                      const std::vector<int>& c, const OriginCounts& origin, const EventCounts& e,
                      const CumulativeResistanceEndpoints& cumulative_resistance) {
    int community_pop = c[S_C] + c[E_CN] + c[E_CR] + c[I_CN] + c[I_CR] + c[R_C];
    int hospital_pop = c[S_H] + c[E_HN] + c[E_HR] + c[I_HN] + c[I_HR] + c[H_CN] + c[H_CR] + c[R_H];
    int total_pop = community_pop + hospital_pop;
    int nonres_inf = c[I_CN] + c[I_HN] + c[H_CN];
    int res_inf = c[I_CR] + c[I_HR] + c[H_CR];
    int all_inf = nonres_inf + res_inf;
    double resistance_prop = all_inf > 0 ? res_inf / static_cast<double>(all_inf) : 0.0;

    // Separate colonised/exposed composition is written as a mechanistic calibration diagnostic.
    // The primary empirical calibration endpoint is resistance among symptomatic infections.
    int nonres_colonised = c[E_CN] + c[E_HN];
    int res_colonised = c[E_CR] + c[E_HR];
    int all_colonised = nonres_colonised + res_colonised;
    double resistance_prop_colonised =
        all_colonised > 0 ? res_colonised / static_cast<double>(all_colonised) : 0.0;

    double resistance_prev_total = total_pop > 0 ? res_inf / static_cast<double>(total_pop) : 0.0;
    double community_res_prev = community_pop > 0 ? (c[E_CR] + c[I_CR]) / static_cast<double>(community_pop) : 0.0;
    int hosp_res = c[E_HR] + c[I_HR] + c[H_CR];
    int hosp_all = c[E_HN] + c[E_HR] + c[I_HN] + c[I_HR] + c[H_CN] + c[H_CR];
    double hospital_res_prop = hosp_all > 0 ? hosp_res / static_cast<double>(hosp_all) : 0.0;

    // Origin-aware endpoints count only episodes acquired in hospital.
    // E_H* and I_H* alone are not necessarily hospital-acquired because community carriers may be admitted for unrelated reasons.
    int hospital_acquired_colonised = origin.true_ha_colonised_in_hospital;
    int hospital_acquired_infected = origin.true_ha_infected_in_hospital;
    int community_acquired_hospitalised = c[H_CN] + c[H_CR];
    double hospital_acquired_colonisation_prev =
        hospital_pop > 0 ? hospital_acquired_colonised / static_cast<double>(hospital_pop) : 0.0;
    double hospital_acquired_disease_prev =
        hospital_pop > 0 ? hospital_acquired_infected / static_cast<double>(hospital_pop) : 0.0;

    metrics_file << scenario << "," << run << "," << day << "," << city << ","
                 << total_pop << "," << community_pop << "," << hospital_pop << ","
                 << nonres_inf << "," << res_inf << "," << resistance_prop << ","
                 << nonres_colonised << "," << res_colonised << ","
                 << resistance_prop_colonised << ","
                 << resistance_prev_total << "," << community_res_prev << "," << hospital_res_prop << ","
                 << hospital_acquired_colonised << "," << hospital_acquired_infected << ","
                 << community_acquired_hospitalised << ","
                 << hospital_acquired_colonisation_prev << "," << hospital_acquired_disease_prev << ","
                 << origin.hospital_attributable_colonised_all_settings << ","
                 << origin.hospital_attributable_infected_all_settings << ","
                 << origin.imported_community_colonised_in_hospital << ","
                 << origin.imported_community_infected_in_hospital << ","
                 << e.abx_C << "," << e.abx_H << ","
                 << e.abx_courses_C << "," << e.abx_courses_H << ","
                 << e.selected_C << "," << e.selected_H << ","
                 << cumulative_resistance.severe_nonres_events << ","
                 << cumulative_resistance.severe_res_events << "\n";
}


// ---------------------- CLI ----------------------

std::map<std::string, std::string> parse_args(int argc, char* argv[]) {
    std::map<std::string, std::string> args;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        if (key.rfind("--", 0) == 0) {
            key = key.substr(2); std::string value = "true";
            if (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) value = argv[++i];
            args[key] = value;
        }
    }
    return args;
}

int main(int argc, char* argv[]) {
    auto args = parse_args(argc, argv);
    std::string scenario = args.count("scenario") ? args["scenario"] : "baseline";
    std::string out_prefix = args.count("out_prefix") ? args["out_prefix"] : "abm";

    Params p;
    if (args.count("params")) read_params_csv(args["params"], p);

    // Allow any scalar parameter in Params to be overridden from the command line (including intervention toggles).
    for (const auto& kv : args) set_param(p, kv.first, kv.second);

    if (args.count("runs")) p.runs = std::stoi(args["runs"]);
    if (args.count("days")) p.days = std::stoi(args["days"]);
    if (args.count("seed")) p.seed = std::stoi(args["seed"]);
    if (args.count("write_every")) p.write_every = std::max(1, std::stoi(args["write_every"]));
    if (args.count("run_offset")) p.run_offset = std::stoi(args["run_offset"]);

    // Preserve the unmodified parameter set for optional baseline burn-in.
    Params pre_intervention_params = p;
    apply_scenario(p, scenario, args);

    Params burn_params = pre_intervention_params;
    burn_params.vacc_on = false;
    burn_params.targeted_vaccination = false;
    burn_params.target_child_d1 = 0.0;
    burn_params.target_child_d2 = 0.0;
    burn_params.target_elderly = 0.0;
    burn_params.target_ic = 0.0;
    burn_params.stewardship_on = false;
    burn_params.lower_admission_on = false;
    burn_params.awareness_on = false;
    finalise_vaccination_and_seasonality_params(burn_params);

    std::vector<std::vector<int>> city_states = read_city_states(args.count("city_states") ? args["city_states"] : "", p);
    int n_cities = static_cast<int>(city_states.size());
    std::vector<AgeComposition> age_comps = read_age_comps(args.count("age_comp") ? args["age_comp"] : "", n_cities);
    std::vector<std::vector<double>> W = read_mobility(args.count("mobility") ? args["mobility"] : "", n_cities);
    auto ses_defaults = default_ses_dist(n_cities);
    auto catch_defaults = default_catchment_dist(n_cities);
    std::vector<std::array<double, N_SES>> ses_dist = read_distribution<N_SES>(args.count("ses_dist") ? args["ses_dist"] : "", n_cities, ses_defaults, "SES distribution");
    std::vector<std::array<double, N_CATCH>> catchment_dist = read_distribution<N_CATCH>(args.count("catchment_dist") ? args["catchment_dist"] : "", n_cities, catch_defaults, "catchment distribution");
    auto sesMix = read_square_matrix<N_SES>(args.count("ses_mixing") ? args["ses_mixing"] : "", default_mixing_matrix<N_SES>(p.ses_mixing), "SES mixing");
    auto catchMix = read_square_matrix<N_CATCH>(args.count("catchment_mixing") ? args["catchment_mixing"] : "", default_mixing_matrix<N_CATCH>(p.catch_mixing), "catchment mixing");
    std::vector<bool> city_vacc_on(n_cities, true);

    std::cout << "Scenario: " << scenario << "\n";
    std::cout << "Runs: " << p.runs << ", days: " << p.days << ", cities: " << n_cities << "\n";
    std::cout << "Population mode: " << p.population_mode << "\n";
    std::cout << "Effective interventions: vaccination="
              << (p.vacc_on ? "true" : "false")
              << ", stewardship=" << (p.stewardship_on ? "true" : "false")
              << ", lower_admission=" << (p.lower_admission_on ? "true" : "false")
              << ", awareness=" << (p.awareness_on ? "true" : "false") << "\n";
    std::cout << "Effective transmission parameters: beta_CN=" << p.beta_CN
              << ", beta_CR=" << p.beta_CR
              << ", beta_HN=" << p.beta_HN
              << ", beta_HR=" << p.beta_HR
              << ", R/N ratio C=" << (p.beta_CN > 0.0 ? p.beta_CR / p.beta_CN : 0.0)
              << ", R/N ratio H=" << (p.beta_HN > 0.0 ? p.beta_HR / p.beta_HN : 0.0)
              << "\n";
    std::cout << "Antibiotic carriage-clearance multipliers: non-resistant="
              << p.abx_carriage_clear_mult_N
              << ", resistant=" << p.abx_carriage_clear_mult_R << "\n";
    std::cout << "Vaccination resistant-effect scale="
              << p.vacc_resistant_effect_scale
              << " (1=same vaccine transmission effect as non-resistant)\n";
    std::cout << "Antibiotic course model: symptomatic_prob_C=" << p.ABX_C
              << ", symptomatic_prob_H=" << p.ABX_H
              << ", background_start_C=" << p.background_ABX_C
              << ", background_start_H=" << p.background_ABX_H
              << ", course_days_C=" << p.abx_course_days_C
              << ", course_days_H=" << p.abx_course_days_H
              << ", alpha_C_per_course=" << p.alpha_C
              << ", alpha_H_per_course=" << p.alpha_H << "\n";
    std::cout << "Effective admission probabilities before risk multipliers: theta_CN="
              << p.theta_CN << ", theta_CR=" << p.theta_CR << "\n";
    std::cout << "Effective vaccination coverage in this scenario: child_d1=" << p.target_child_d1
              << ", child_d2=" << p.target_child_d2
              << ", elderly=" << p.target_elderly
              << ", immunocompromised=" << p.target_ic << "\n";
    std::cout << "Seasonality: " << (p.seasonality_on ? "true" : "false")
              << ", beta amplitude=" << p.seasonal_beta_amp
              << ", progression amplitude=" << p.seasonal_delta_amp
              << ", peak day=" << p.seasonal_peak_day << "\n";
    std::cout << "Vaccination timing: initialise_at_target="
              << (p.vacc_initialise_at_target ? "true" : "false")
              << ", start day=" << p.vacc_start_day
              << ", rollout days=" << p.vacc_rollout_days
              << ", burn-in days=" << p.burn_in_days << "\n";
    std::cout << "Age transmission multipliers: preschool source=" << p.child_source_mult
              << ", preschool recipient=" << p.child_recipient_mult
              << ", school recipient=" << p.school_recipient_mult << "\n";
    std::cout << "Carriage clearance per day: preschool=" << p.carriage_clear_child
              << ", school=" << p.carriage_clear_school
              << ", adult=" << p.carriage_clear_adult
              << ", elderly=" << p.carriage_clear_elderly
              << ", clear_to_recovered=" << (p.carriage_clear_to_recovered ? "true" : "false") << "\n";
    std::cout << "Awareness community-transmission multiplier="
              << p.awareness_beta_C_mult << "\n";
    std::cout << "Demography: " << (p.demography_on ? "true" : "false")
              << ", annual birth rate=" << p.annual_birth_rate
              << ", child group ends at day=" << p.child_clinical_max_age_days
              << ", elderly begins at day=" << p.elderly_min_age_days << "\n";
    std::cout << "Pathway tracking: "
              << (p.pathway_tracking_on ? "true" : "false")
              << ", aggregation window=" << p.pathway_bin_days << " days\n";
    std::cout << "Minimal output mode: "
              << (p.minimal_output ? "true" : "false")
              << " (events/metrics/config retained)\n";

    // With --out_prefix .../abm and --scenario awareness, all awareness outputs use the requested prefix abm_awareness.
    std::string base = out_prefix + "_" + scenario;

    // Create the requested output directory and fail immediately if it cannot be created.
    std::string directory_error;
    if (!ensure_parent_directory(base, directory_error)) {
        std::cerr << "Error: " << directory_error << "\n";
        return 1;
    }

    std::ofstream states_file(base + "_results.csv");
    std::ofstream events_file(base + "_events.csv");
    std::ofstream age_file(base + "_ageresults.csv");
    std::ofstream cov_file(base + "_coverage.csv");
    std::ofstream mix_file(base + "_mixing.csv");
    std::ofstream ses_file(base + "_sesresults.csv");
    std::ofstream catch_file(base + "_catchmentresults.csv");
    std::ofstream ses_catch_file(base + "_ses_catchment_results.csv");
    std::ofstream metrics_file(base + "_metrics.csv");
    std::ofstream pathway_file(base + "_transmission_pathways.csv");
    std::ofstream resistance_strata_file(base + "_resistance_events_stratified.csv");
    std::ofstream config_file(base + "_config.csv");

    auto require_output_stream = [](const std::ofstream& stream,
                                    const std::string& path) {
        if (!stream.is_open() || !stream.good()) {
            std::cerr << "Error: could not open output file " << path << "\n";
            std::exit(EXIT_FAILURE);
        }
    };

    require_output_stream(states_file, base + "_results.csv");
    require_output_stream(events_file, base + "_events.csv");
    require_output_stream(age_file, base + "_ageresults.csv");
    require_output_stream(cov_file, base + "_coverage.csv");
    require_output_stream(mix_file, base + "_mixing.csv");
    require_output_stream(ses_file, base + "_sesresults.csv");
    require_output_stream(catch_file, base + "_catchmentresults.csv");
    require_output_stream(ses_catch_file, base + "_ses_catchment_results.csv");
    require_output_stream(metrics_file, base + "_metrics.csv");
    require_output_stream(pathway_file, base + "_transmission_pathways.csv");
    require_output_stream(
        resistance_strata_file, base + "_resistance_events_stratified.csv"
    );
    require_output_stream(config_file, base + "_config.csv");

    write_state_header(states_file);
    write_event_header(events_file);
    write_age_header(age_file);
    write_cov_header(cov_file);
    write_mix_header(mix_file);
    write_ses_header(ses_file);
    write_catchment_header(catch_file);
    write_ses_catchment_header(ses_catch_file);
    write_metrics_header(metrics_file);
    write_pathway_header(pathway_file);
    write_resistance_strata_header(resistance_strata_file);

    config_file << "parameter,value\n";
    config_file << "model_version," << MODEL_VERSION << "\n";
    config_file << "model_schema_revision," << MODEL_SCHEMA_REVISION << "\n";
    config_file << "resistance_definition,aggregate_AMR_any_resistance\n";
    config_file << "resistance_calibration_endpoint,hospital_linked_symptomatic_events\n";
    config_file << "resistance_calibration_base_case,alphaC_0.06_alphaH_0.12_ratio_1.00\n";
    config_file << "resistance_calibration_target_centre,0.258\n";
    config_file << "resistance_calibration_target_lower,0.20\n";
    config_file << "resistance_calibration_target_upper,0.30\n";
    config_file << "resistance_calibration_target_basis,England_IPD_WGS_2017_2020_any_AMR_gene\n";
    config_file << "resistance_parameters_calibrated,"
                << (p.resistance_parameters_calibrated ? 1 : 0) << "\n";
    config_file << "compiled_date," << __DATE__ << "\n";
    config_file << "compiled_time," << __TIME__ << "\n";
    config_file << "scenario," << scenario << "\n";
    config_file << "output_base," << base << "\n";
    config_file << "population_mode," << p.population_mode << "\n";
    config_file << "runs," << p.runs << "\n";
    config_file << "days," << p.days << "\n";
    config_file << "seed," << p.seed << "\n";
    config_file << "run_offset," << p.run_offset << "\n";
    config_file << "write_every," << p.write_every << "\n";
    config_file << "params_file," << (args.count("params") ? args.at("params") : "<default>") << "\n";
    config_file << "city_states_file," << (args.count("city_states") ? args.at("city_states") : "<default>") << "\n";
    config_file << "age_comp_file," << (args.count("age_comp") ? args.at("age_comp") : "<default>") << "\n";
    config_file << "mobility_file," << (args.count("mobility") ? args.at("mobility") : "<default>") << "\n";
    config_file << "ses_dist_file," << (args.count("ses_dist") ? args.at("ses_dist") : "<default>") << "\n";
    config_file << "catchment_dist_file," << (args.count("catchment_dist") ? args.at("catchment_dist") : "<default>") << "\n";
    config_file << "ses_mixing_file," << (args.count("ses_mixing") ? args.at("ses_mixing") : "<default>") << "\n";
    config_file << "catchment_mixing_file," << (args.count("catchment_mixing") ? args.at("catchment_mixing") : "<default>") << "\n";

    // Base parameters are recorded before intervention multipliers are applied.
    // These fields must match across scenario runs intended for comparison.
    config_file << "base_beta_CN," << pre_intervention_params.beta_CN << "\n";
    config_file << "base_beta_CR," << pre_intervention_params.beta_CR << "\n";
    config_file << "base_beta_HN," << pre_intervention_params.beta_HN << "\n";
    config_file << "base_beta_HR," << pre_intervention_params.beta_HR << "\n";
    config_file << "base_delta_CN," << pre_intervention_params.delta_CN << "\n";
    config_file << "base_delta_CR," << pre_intervention_params.delta_CR << "\n";
    config_file << "base_delta_HN," << pre_intervention_params.delta_HN << "\n";
    config_file << "base_delta_HR," << pre_intervention_params.delta_HR << "\n";
    config_file << "base_theta_CN," << pre_intervention_params.theta_CN << "\n";
    config_file << "base_theta_CR," << pre_intervention_params.theta_CR << "\n";
    config_file << "base_alpha_C," << pre_intervention_params.alpha_C << "\n";
    config_file << "base_alpha_H," << pre_intervention_params.alpha_H << "\n";
    config_file << "base_ABX_C," << pre_intervention_params.ABX_C << "\n";
    config_file << "base_ABX_H," << pre_intervention_params.ABX_H << "\n";
    config_file << "base_background_ABX_C," << pre_intervention_params.background_ABX_C << "\n";
    config_file << "base_background_ABX_H," << pre_intervention_params.background_ABX_H << "\n";
    config_file << "base_abx_course_days_C," << pre_intervention_params.abx_course_days_C << "\n";
    config_file << "base_abx_course_days_H," << pre_intervention_params.abx_course_days_H << "\n";
    config_file << "base_abx_carriage_clear_mult_N," << pre_intervention_params.abx_carriage_clear_mult_N << "\n";
    config_file << "base_abx_carriage_clear_mult_R," << pre_intervention_params.abx_carriage_clear_mult_R << "\n";
    config_file << "base_resistant_transmission_ratio_C,"
                << (pre_intervention_params.beta_CN > 0.0 ? pre_intervention_params.beta_CR / pre_intervention_params.beta_CN : 0.0) << "\n";
    config_file << "base_resistant_transmission_ratio_H,"
                << (pre_intervention_params.beta_HN > 0.0 ? pre_intervention_params.beta_HR / pre_intervention_params.beta_HN : 0.0) << "\n";

    config_file << "effective_beta_CN," << p.beta_CN << "\n";
    config_file << "effective_beta_CR," << p.beta_CR << "\n";
    config_file << "effective_beta_HN," << p.beta_HN << "\n";
    config_file << "effective_beta_HR," << p.beta_HR << "\n";
    config_file << "effective_delta_CN," << p.delta_CN << "\n";
    config_file << "effective_delta_CR," << p.delta_CR << "\n";
    config_file << "effective_delta_HN," << p.delta_HN << "\n";
    config_file << "effective_delta_HR," << p.delta_HR << "\n";
    config_file << "effective_theta_CN," << p.theta_CN << "\n";
    config_file << "effective_theta_CR," << p.theta_CR << "\n";
    config_file << "effective_alpha_C," << p.alpha_C << "\n";
    config_file << "effective_alpha_H," << p.alpha_H << "\n";
    config_file << "effective_ABX_C," << p.ABX_C << "\n";
    config_file << "effective_ABX_H," << p.ABX_H << "\n";
    config_file << "effective_background_ABX_C," << p.background_ABX_C << "\n";
    config_file << "effective_background_ABX_H," << p.background_ABX_H << "\n";
    config_file << "effective_abx_course_days_C," << p.abx_course_days_C << "\n";
    config_file << "effective_abx_course_days_H," << p.abx_course_days_H << "\n";
    config_file << "effective_abx_carriage_clear_mult_N," << p.abx_carriage_clear_mult_N << "\n";
    config_file << "effective_abx_carriage_clear_mult_R," << p.abx_carriage_clear_mult_R << "\n";
    config_file << "effective_resistant_transmission_ratio_C,"
                << (p.beta_CN > 0.0 ? p.beta_CR / p.beta_CN : 0.0) << "\n";
    config_file << "effective_resistant_transmission_ratio_H,"
                << (p.beta_HN > 0.0 ? p.beta_HR / p.beta_HN : 0.0) << "\n";
    config_file << "base_selection_pressure_C," << pre_intervention_params.background_ABX_C * pre_intervention_params.alpha_C << "\n";
    config_file << "base_selection_pressure_H," << pre_intervention_params.background_ABX_H * pre_intervention_params.alpha_H << "\n";
    config_file << "effective_selection_pressure_C," << p.background_ABX_C * p.alpha_C << "\n";
    config_file << "effective_selection_pressure_H," << p.background_ABX_H * p.alpha_H << "\n";
    config_file << "base_symptomatic_selection_probability_C," << pre_intervention_params.ABX_C * pre_intervention_params.alpha_C << "\n";
    config_file << "base_symptomatic_selection_probability_H," << pre_intervention_params.ABX_H * pre_intervention_params.alpha_H << "\n";
    config_file << "effective_symptomatic_selection_probability_C," << p.ABX_C * p.alpha_C << "\n";
    config_file << "effective_symptomatic_selection_probability_H," << p.ABX_H * p.alpha_H << "\n";

    config_file << "rho_CN," << p.rho_CN << "\n";
    config_file << "rho_CR," << p.rho_CR << "\n";
    config_file << "rho_CHN," << p.rho_CHN << "\n";
    config_file << "rho_CHR," << p.rho_CHR << "\n";
    config_file << "rho_HN," << p.rho_HN << "\n";
    config_file << "rho_HR," << p.rho_HR << "\n";
    config_file << "omega," << p.omega << "\n";
    config_file << "phi_H," << p.phi_H << "\n";
    config_file << "travel_prob," << p.travel_prob << "\n";
    config_file << "return_home_prob," << p.return_home_prob << "\n";
    config_file << "demography_on," << (p.demography_on ? 1 : 0) << "\n";
    config_file << "annual_birth_rate," << p.annual_birth_rate << "\n";
    config_file << "mortality_q0," << p.mortality_q0 << "\n";
    config_file << "mortality_q1_4," << p.mortality_q1_4 << "\n";
    config_file << "mortality_q5_14," << p.mortality_q5_14 << "\n";
    config_file << "mortality_q15_24," << p.mortality_q15_24 << "\n";
    config_file << "mortality_q25_44," << p.mortality_q25_44 << "\n";
    config_file << "mortality_q45_64," << p.mortality_q45_64 << "\n";
    config_file << "mortality_q65_74," << p.mortality_q65_74 << "\n";
    config_file << "mortality_q75_84," << p.mortality_q75_84 << "\n";
    config_file << "mortality_q85_94," << p.mortality_q85_94 << "\n";
    config_file << "mortality_q95plus," << p.mortality_q95plus << "\n";
    config_file << "child_clinical_max_age_days," << p.child_clinical_max_age_days << "\n";
    config_file << "elderly_min_age_days," << p.elderly_min_age_days << "\n";
    config_file << "initial_elderly_max_age_days," << p.initial_elderly_max_age_days << "\n";
    config_file << "pathway_tracking_on," << (p.pathway_tracking_on ? 1 : 0) << "\n";
    config_file << "pathway_bin_days," << p.pathway_bin_days << "\n";
    config_file << "minimal_output," << (p.minimal_output ? 1 : 0) << "\n";
    config_file << "prog_child_mult," << p.prog_child_mult << "\n";
    config_file << "prog_elderly_mult," << p.prog_elderly_mult << "\n";
    config_file << "prog_ic_mult," << p.prog_ic_mult << "\n";
    config_file << "theta_child_mult," << p.theta_child_mult << "\n";
    config_file << "theta_elderly_mult," << p.theta_elderly_mult << "\n";
    config_file << "theta_ic_mult," << p.theta_ic_mult << "\n";
    config_file << "ses_abx_q1_mult," << p.ses_abx_q1_mult << "\n";
    config_file << "ses_abx_q2_mult," << p.ses_abx_q2_mult << "\n";
    config_file << "ses_abx_q3_mult," << p.ses_abx_q3_mult << "\n";
    config_file << "ses_abx_q4_mult," << p.ses_abx_q4_mult << "\n";
    config_file << "ses_abx_q5_mult," << p.ses_abx_q5_mult << "\n";

    config_file << "vacc_on," << (p.vacc_on ? 1 : 0) << "\n";
    config_file << "stewardship_on," << (p.stewardship_on ? 1 : 0) << "\n";
    config_file << "lower_admission_on," << (p.lower_admission_on ? 1 : 0) << "\n";
    config_file << "awareness_on," << (p.awareness_on ? 1 : 0) << "\n";
    config_file << "beta_HN," << p.beta_HN << "\n";
    config_file << "beta_HR," << p.beta_HR << "\n";
    config_file << "stewardship_ABX_C_mult," << p.stewardship_ABX_C_mult << "\n";
    config_file << "stewardship_ABX_H_mult," << p.stewardship_ABX_H_mult << "\n";
    config_file << "stewardship_alpha_C_mult," << p.stewardship_alpha_C_mult << "\n";
    config_file << "stewardship_alpha_H_mult," << p.stewardship_alpha_H_mult << "\n";
    config_file << "lower_admission_theta_CN_mult," << p.lower_admission_theta_CN_mult << "\n";
    config_file << "lower_admission_theta_CR_mult," << p.lower_admission_theta_CR_mult << "\n";
    config_file << "awareness_beta_C_mult," << p.awareness_beta_C_mult << "\n";
    config_file << "gamma," << p.gamma << "\n";
    config_file << "kappa," << p.kappa << "\n";
    config_file << "target_child_d1," << p.target_child_d1 << "\n";
    config_file << "target_child_d2," << p.target_child_d2 << "\n";
    config_file << "target_elderly," << p.target_elderly << "\n";
    config_file << "target_ic," << p.target_ic << "\n";
    config_file << "VE_child1_acq," << p.VE_child1_acq << "\n";
    config_file << "VE_child1_prog," << p.VE_child1_prog << "\n";
    config_file << "VE_child1_hosp," << p.VE_child1_hosp << "\n";
    config_file << "VE_child2_acq," << p.VE_child2_acq << "\n";
    config_file << "VE_child2_prog," << p.VE_child2_prog << "\n";
    config_file << "VE_child2_hosp," << p.VE_child2_hosp << "\n";
    config_file << "VE_elderly_acq," << p.VE_elderly_acq << "\n";
    config_file << "VE_elderly_prog," << p.VE_elderly_prog << "\n";
    config_file << "VE_elderly_hosp," << p.VE_elderly_hosp << "\n";
    config_file << "VE_ic_boost_acq," << p.VE_ic_boost_acq << "\n";
    config_file << "VE_ic_boost_prog," << p.VE_ic_boost_prog << "\n";
    config_file << "VE_ic_boost_hosp," << p.VE_ic_boost_hosp << "\n";
    config_file << "VE_child1_source," << p.VE_child1_source << "\n";
    config_file << "VE_child2_source," << p.VE_child2_source << "\n";
    config_file << "VE_elderly_source," << p.VE_elderly_source << "\n";
    config_file << "VE_ic_boost_source," << p.VE_ic_boost_source << "\n";
    config_file << "vacc_resistant_effect_scale," << p.vacc_resistant_effect_scale << "\n";
    config_file << "vacc_initialise_at_target," << (p.vacc_initialise_at_target ? 1 : 0) << "\n";
    config_file << "vacc_start_day," << p.vacc_start_day << "\n";
    config_file << "vacc_rollout_days," << p.vacc_rollout_days << "\n";
    config_file << "burn_in_days," << p.burn_in_days << "\n";
    config_file << "preschool_max_age_days," << p.preschool_max_age_days << "\n";
    config_file << "school_max_age_days," << p.school_max_age_days << "\n";
    config_file << "child_source_mult," << p.child_source_mult << "\n";
    config_file << "school_source_mult," << p.school_source_mult << "\n";
    config_file << "adult_source_mult," << p.adult_source_mult << "\n";
    config_file << "elderly_source_mult," << p.elderly_source_mult << "\n";
    config_file << "child_recipient_mult," << p.child_recipient_mult << "\n";
    config_file << "school_recipient_mult," << p.school_recipient_mult << "\n";
    config_file << "adult_recipient_mult," << p.adult_recipient_mult << "\n";
    config_file << "elderly_recipient_mult," << p.elderly_recipient_mult << "\n";
    config_file << "carriage_clear_child," << p.carriage_clear_child << "\n";
    config_file << "carriage_clear_school," << p.carriage_clear_school << "\n";
    config_file << "carriage_clear_adult," << p.carriage_clear_adult << "\n";
    config_file << "carriage_clear_elderly," << p.carriage_clear_elderly << "\n";
    config_file << "carriage_clear_hospital_mult," << p.carriage_clear_hospital_mult << "\n";
    config_file << "carriage_clear_to_recovered," << (p.carriage_clear_to_recovered ? 1 : 0) << "\n";
    config_file << "established_child_vacc_max_age_days," << p.established_child_vacc_max_age_days << "\n";
    config_file << "rollout_child_catchup_max_age_days," << p.rollout_child_catchup_max_age_days << "\n";
    config_file << "seasonality_on," << (p.seasonality_on ? 1 : 0) << "\n";
    config_file << "seasonal_beta_amp," << p.seasonal_beta_amp << "\n";
    config_file << "seasonal_delta_amp," << p.seasonal_delta_amp << "\n";
    config_file << "seasonal_peak_day," << p.seasonal_peak_day << "\n";
    for (int city = 0; city < n_cities; ++city) {
        long long city_total = 0;
        long long weighted_checksum = 0;
        for (int compartment = 0; compartment < N_COMP; ++compartment) {
            city_total += city_states[city][compartment];
            weighted_checksum += static_cast<long long>(compartment + 1) *
                                 city_states[city][compartment];
        }
        config_file << "initial_city_" << city << "_population," << city_total << "\n";
        config_file << "initial_city_" << city << "_state_checksum,"
                    << weighted_checksum << "\n";
    }

    for (int run = 0; run < p.runs; ++run) {
        int run_seed = p.seed + p.run_offset + run;
        rng.seed(run_seed);
        demography_rng.seed(run_seed + 2000003);
        trace_rng.seed(run_seed + 4000037);
        std::vector<Agent> agents = create_agents(
            city_states, age_comps, ses_dist, catchment_dist, p
        );
        int next_agent_id = static_cast<int>(agents.size());

        // Optional baseline burn-in reduces dependence on arbitrary initial compartment counts.
        // Ageing, demographic turnover and vaccination are deliberately disabled during burn-in so follow-up day 0 retains the specified city demographic composition.
        for (int burn_day = 1; burn_day <= p.burn_in_days; ++burn_day) {
            std::vector<EventCounts> burn_events(n_cities);
            move_agents(agents, W, burn_params, catchment_dist);
            FOI burn_foi = calculate_foi(
                agents, n_cities, burn_params, sesMix, catchMix, burn_day);
            update_agents(agents, burn_foi, burn_params, burn_events, burn_day);
        }

        // A separate vaccination stream prevents vaccination assignment from changing the synthetic population or the baseline transition stream.
        // This initialisation is skipped in rollout mode.
        initialise_vaccination(agents, p, run_seed + 1000003, city_vacc_on);

        // Vaccination status may be initialised at target, but baseline and vaccination runs retain identical day-zero epidemiological compartments.

        if (run == 0) std::cout << "Total agents per run: " << agents.size() << "\n";

        std::vector<EventCounts> last_events(n_cities); // zeros for day 0 metrics/events
        std::vector<CumulativeResistanceEndpoints> cumulative_resistance(n_cities);
        PathwayCounts pathway_counts;
        ResistanceCounts resistance_counts;
        int pathway_window_start = 1;
        int run_id = p.run_offset + run;

        for (int day = 0; day <= p.days; ++day) {
            std::vector<EventCounts> events(n_cities);
            if (day > 0) {
                update_ages(agents, age_comps, p);
                apply_demography(
                    agents, p, ses_dist, catchment_dist, events, next_agent_id
                );
                apply_vaccination(agents, p, day, city_vacc_on, events);
                move_agents(agents, W, p, catchment_dist);
                FOI foi = calculate_foi(
                    agents, n_cities, p, sesMix, catchMix, day
                );
                update_agents(
                    agents, foi, p, events, day,
                    p.pathway_tracking_on ? &pathway_counts : nullptr,
                    p.pathway_tracking_on ? &resistance_counts : nullptr
                );
                for (int city = 0; city < n_cities; ++city) {
                    cumulative_resistance[city].severe_nonres_events +=
                        events[city].hosp_CN + events[city].prog_HN;
                    cumulative_resistance[city].severe_res_events +=
                        events[city].hosp_CR + events[city].prog_HR;
                }
                last_events = events;

                if (
                    p.pathway_tracking_on &&
                    (day % p.pathway_bin_days == 0 || day == p.days)
                ) {
                    write_pathway_window(
                        pathway_file, scenario, run_id,
                        pathway_window_start, day, pathway_counts
                    );
                    write_resistance_strata_window(
                        resistance_strata_file, scenario, run_id,
                        pathway_window_start, day, resistance_counts
                    );
                    pathway_counts.clear();
                    resistance_counts.clear();
                    pathway_window_start = day + 1;
                }
            }

            if (day % p.write_every == 0 || day == p.days) {
                auto counts = count_agents(agents, n_cities);
                auto origin_counts = count_acquisition_origins(agents, n_cities);
                for (int city = 0; city < n_cities; ++city) {
                    if (!p.minimal_output) {
                        states_file << scenario << "," << run_id << "," << day << "," << city;
                        for (int val : counts[city]) states_file << "," << val;
                        states_file << "\n";
                    }
                    write_event_row(
                        events_file, scenario, run_id, day, city,
                        (day == 0 ? last_events[city] : events[city])
                    );
                    write_metric_row(
                        metrics_file, scenario, run_id, day, city,
                        counts[city], origin_counts[city],
                        (day == 0 ? last_events[city] : events[city]),
                        cumulative_resistance[city]
                    );
                }

                if (!p.minimal_output) {
                    auto age_counts = count_by_city_and_age(agents, n_cities);
                    for (int city = 0; city < n_cities; ++city) for (int g = 0; g < 4; ++g) {
                        age_file << scenario << "," << run_id << "," << day << "," << city << "," << g;
                        for (int comp = 0; comp < N_COMP; ++comp) age_file << "," << age_counts[city][g][comp];
                        age_file << "\n";
                    }

                    auto cov_counts = count_vaccination_coverage(agents, n_cities);
                    for (int city = 0; city < n_cities; ++city) for (int g = 0; g < 4; ++g) {
                        auto& s = cov_counts[city][g];
                        cov_file << scenario << "," << run_id << "," << day << "," << city << "," << g
                                 << "," << s[0] << "," << s[1] << "," << s[2] << "," << s[3] << "," << s[4] << "," << s[5] << "\n";
                    }

                    auto mix = count_mixing(agents, n_cities);
                    for (int h = 0; h < n_cities; ++h) for (int c = 0; c < n_cities; ++c) {
                        mix_file << scenario << "," << run_id << "," << day << "," << h << "," << c << "," << mix[h][c] << "\n";
                    }

                    auto ses_counts = count_by_city_ses(agents, n_cities);
                    for (int city = 0; city < n_cities; ++city) for (int s = 0; s < N_SES; ++s) {
                        ses_file << scenario << "," << run_id << "," << day << "," << city << "," << (s + 1);
                        for (int k = 0; k < N_COMM; ++k) ses_file << "," << ses_counts[city][s][k];
                        ses_file << "\n";
                    }

                    auto catch_counts = count_by_city_catchment(agents, n_cities);
                    for (int city = 0; city < n_cities; ++city) for (int z = 0; z < N_CATCH; ++z) {
                        catch_file << scenario << "," << run_id << "," << day << "," << city << "," << (z + 1);
                        for (int k = 0; k < N_COMM; ++k) catch_file << "," << catch_counts[city][z][k];
                        catch_file << "\n";
                    }

                    auto sc_counts = count_by_city_ses_catchment(agents, n_cities);
                    for (int city = 0; city < n_cities; ++city) for (int s = 0; s < N_SES; ++s) for (int z = 0; z < N_CATCH; ++z) {
                        ses_catch_file << scenario << "," << run_id << "," << day << "," << city << "," << (s + 1) << "," << (z + 1);
                        for (int k = 0; k < N_COMM; ++k) ses_catch_file << "," << sc_counts[city][s][z][k];
                        ses_catch_file << "\n";
                    }
                }
            }
        }
        std::cout << "Completed run " << (run + 1) << " / " << p.runs << "\n";
    }
    std::cout << "Simulation complete. Output prefix: " << base << "\n";
    return 0;
}