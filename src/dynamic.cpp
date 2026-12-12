#include "openmc/dynamic.h"

#include <algorithm> // for sort, min, max
#include <chrono>
#include <cmath>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>

#include <fmt/core.h>

#include "openmc/bank.h"
#include "openmc/capi.h"
#include "openmc/constants.h"
#include "openmc/error.h"
#include "openmc/file_utils.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/mgxs_interface.h"
#include "openmc/nuclide.h"
#include "openmc/output.h"
#include "openmc/particle.h"
#include "openmc/random_lcg.h"
#include "openmc/reaction.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/source.h"
#include "openmc/tallies/tally.h"
#include "openmc/timer.h"

namespace openmc {

//==============================================================================
// Settings
//==============================================================================

namespace settings {

bool dynamic_on {false};
vector<double> dynamic_times;
int64_t dynamic_n_neutrons {-1};
int64_t dynamic_n_precursors {-1};
std::string dynamic_ic_file;
double dynamic_keff {-1.0};
std::string dynamic_output {"dynamic.h5"};

} // namespace settings

namespace dynamic {

//==============================================================================
// Module state
//==============================================================================

namespace {

// Names of the columns of the per-step result table. Weights and rates are
// normalized by the total neutron weight at t_0 of the replica (W0).
const vector<std::string> BASE_COLUMNS {
  "t_start",            // [s]
  "t_end",              // [s]
  "n_source",           // number of source sites transported in the step
  "source_weight",      // weight of census + delayed source / W0
  "delayed_weight",     // weight emitted by forced decay in the step / W0
  "neutron_weight",     // census neutron weight at t_end / W0
  "precursor_weight",   // precursor weight at t_end / W0
  "fission_rate",       // step-averaged fission rate / W0 [1/s]
  "nu_fission_rate",    // step-averaged nu-fission rate / W0 [1/s]
  "neutron_density",    // step-averaged neutron population / W0
  "n_census",           // number of census sites before combing
  "n_precursors",       // number of precursor sites before combing
  "wall_time",          // wall-clock time of the step [s]
  "delayed_source_rate" // sum lambda*C at t_end / W0 [1/s]
};

// Transient state (all banks are local to the MPI rank)
vector<SourceSite> census_bank;
vector<PrecursorSite> precursor_bank;
vector<SourceSite> new_census;
vector<PrecursorSite> new_precursors;
int step_index {0};
int replica_index {-1};
bool replica_running {false};
double W0 {1.0};
double user_time_cutoff {INFTY};
int64_t user_n_particles {-1};

// Results: results[(replica*n_steps + step)*N_RESULT_COLUMNS + col]
vector<double> results;
// Initial state per replica: neutron weight, precursor weight, lambda*C (all
// normalized by W0, so the first entry is 1)
vector<double> initial_state;
int n_replicas_done {0};

// Initial-condition file cache (identical on all ranks)
bool ic_loaded {false};
vector<SourceSite> ic_file_neutrons;
vector<PrecursorSite> ic_file_precursors;
double ic_file_keff {1.0};

// Thread-private track-length accumulators (transient)
double acc_fission {0.0};
double acc_nu_fission {0.0};
double acc_density {0.0};
#pragma omp threadprivate(acc_fission, acc_nu_fission, acc_density)

// Initial-condition writer state (eigenvalue)
double ic_acc_time {0.0}; // sum wgt*dt (neutron "time weight")
double ic_acc_prod {0.0}; // sum of delayed-neutron production rate
#pragma omp threadprivate(ic_acc_time, ic_acc_prod)
double ic_rate_n {0.0}; // neutron sites per unit time weight
double ic_rate_p {0.0}; // precursor sites per unit production
bool ic_rates_set {false};
double ic_sum_time_active {0.0};
double ic_sum_prod_active {0.0};
vector<SourceSite> ic_neutrons;
vector<PrecursorSite> ic_precursors;

//------------------------------------------------------------------------------
// Small helpers
//------------------------------------------------------------------------------

int n_steps()
{
  return static_cast<int>(settings::dynamic_times.size()) - 1;
}

//! Counter-based random numbers (SplitMix64) for the initial-condition
//! sampler. These do not touch the particle's random number streams, so the
//! eigenvalue calculation itself is unchanged when an initial condition is
//! written.
struct HashRng {
  uint64_t s;
  explicit HashRng(uint64_t key) : s(key ^ 0x2545F4914F6CDD1DULL) {}
  double next()
  {
    s += 0x9E3779B97F4A7C15ULL;
    uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return (z >> 11) * 0x1.0p-53;
  }
};

uint64_t ic_key(const Particle& p)
{
  return (static_cast<uint64_t>(overall_generation()) << 36) +
         static_cast<uint64_t>(p.id());
}

double global_sum(double x)
{
#ifdef OPENMC_MPI
  double y;
  MPI_Allreduce(&x, &y, 1, MPI_DOUBLE, MPI_SUM, mpi::intracomm);
  return y;
#else
  return x;
#endif
}

int64_t global_sum(int64_t x)
{
#ifdef OPENMC_MPI
  int64_t y;
  MPI_Allreduce(&x, &y, 1, MPI_INT64_T, MPI_SUM, mpi::intracomm);
  return y;
#else
  return x;
#endif
}

int64_t exclusive_scan(int64_t x)
{
#ifdef OPENMC_MPI
  int64_t start = 0;
  MPI_Exscan(&x, &start, 1, MPI_INT64_T, MPI_SUM, mpi::intracomm);
  if (mpi::rank == 0)
    start = 0;
  return start;
#else
  return 0;
#endif
}

//! Target index ranges when n items are split evenly over the ranks (same
//! rule as calculate_work)
vector<int64_t> even_split(int64_t n)
{
  vector<int64_t> idx(mpi::n_procs + 1, 0);
  int64_t min_work = n / mpi::n_procs;
  int64_t remainder = n % mpi::n_procs;
  for (int i = 0; i < mpi::n_procs; ++i) {
    idx[i + 1] = idx[i] + (i < remainder ? min_work + 1 : min_work);
  }
  return idx;
}

//! Redistribute a bank so that every rank holds an even share (in order).
template<typename T>
void rebalance(vector<T>& bank)
{
#ifdef OPENMC_MPI
  if (mpi::n_procs == 1)
    return;
  int64_t n = bank.size();
  vector<int64_t> counts(mpi::n_procs);
  MPI_Allgather(
    &n, 1, MPI_INT64_T, counts.data(), 1, MPI_INT64_T, mpi::intracomm);
  vector<int64_t> start(mpi::n_procs + 1, 0);
  for (int r = 0; r < mpi::n_procs; ++r)
    start[r + 1] = start[r] + counts[r];
  auto target = even_split(start.back());

  const int64_t sz = sizeof(T);
  vector<int> scount(mpi::n_procs, 0), sdispl(mpi::n_procs, 0);
  vector<int> rcount(mpi::n_procs, 0), rdispl(mpi::n_procs, 0);
  int64_t my_lo = start[mpi::rank];
  int64_t my_hi = start[mpi::rank + 1];
  for (int r = 0; r < mpi::n_procs; ++r) {
    int64_t lo = std::max(my_lo, target[r]);
    int64_t hi = std::min(my_hi, target[r + 1]);
    if (hi > lo) {
      scount[r] = static_cast<int>((hi - lo) * sz);
      sdispl[r] = static_cast<int>((lo - my_lo) * sz);
    }
  }
  int64_t t_lo = target[mpi::rank];
  int64_t t_hi = target[mpi::rank + 1];
  for (int r = 0; r < mpi::n_procs; ++r) {
    int64_t lo = std::max(t_lo, start[r]);
    int64_t hi = std::min(t_hi, start[r + 1]);
    if (hi > lo) {
      rcount[r] = static_cast<int>((hi - lo) * sz);
      rdispl[r] = static_cast<int>((lo - t_lo) * sz);
    }
  }
  vector<T> out(t_hi - t_lo);
  MPI_Alltoallv(bank.data(), scount.data(), sdispl.data(), MPI_BYTE,
    out.data(), rcount.data(), rdispl.data(), MPI_BYTE, mpi::intracomm);
  bank = std::move(out);
#endif
}

//! Gather a distributed bank on the master rank (in rank order)
template<typename T>
vector<T> gather_to_master(const vector<T>& bank)
{
#ifdef OPENMC_MPI
  if (mpi::n_procs > 1) {
    int n = static_cast<int>(bank.size() * sizeof(T));
    vector<int> counts(mpi::n_procs), displs(mpi::n_procs, 0);
    MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, mpi::intracomm);
    int64_t total = 0;
    if (mpi::master) {
      for (int r = 0; r < mpi::n_procs; ++r) {
        displs[r] = static_cast<int>(total);
        total += counts[r];
      }
    }
    vector<T> out(mpi::master ? total / sizeof(T) : 0);
    MPI_Gatherv(bank.data(), n, MPI_BYTE, out.data(), counts.data(),
      displs.data(), MPI_BYTE, 0, mpi::intracomm);
    return out;
  }
#endif
  return bank;
}

//! Uniform combing of a bank distributed over the MPI ranks.
//!
//! Site j is selected k_j times with E[k_j] = n_target*I_j/sum(I), and every
//! copy receives weight w_j * (sum(I)/n_target) / I_j, so that the expected
//! weight of every site is preserved [Variansyah et al., NSE 196 (2022)].
//! With I_j = w_j this is the usual weight comb (all copies get the same
//! weight sum(w)/n_target, and the total weight is preserved exactly).
//!
//! \param bank      Local part of the bank (must be ordered identically on
//!                  every run for reproducibility)
//! \param n_target  Global number of sites after combing
//! \param seed      Random number seed (identical on all ranks)
//! \param imp       Importance I_j >= 0 of a site
//! \return Local part of the combed bank (not load balanced)
template<typename T, typename F>
vector<T> comb(const vector<T>& bank, int64_t n_target, uint64_t seed, F imp)
{
  vector<T> out;
  vector<double> cum(bank.size());
  double local = 0.0;
  for (size_t j = 0; j < bank.size(); ++j) {
    local += imp(bank[j]);
    cum[j] = local;
  }

  // Exact, rank-consistent partition of [0, total)
  vector<double> all(mpi::n_procs, local);
#ifdef OPENMC_MPI
  MPI_Allgather(
    &local, 1, MPI_DOUBLE, all.data(), 1, MPI_DOUBLE, mpi::intracomm);
#endif
  double start = 0.0;
  double total = 0.0;
  int first_nonempty = -1;
  int last_nonempty = -1;
  for (int r = 0; r < mpi::n_procs; ++r) {
    if (r == mpi::rank)
      start = total;
    total += all[r];
    if (all[r] > 0.0) {
      if (first_nonempty < 0)
        first_nonempty = r;
      last_nonempty = r;
    }
  }
  if (total <= 0.0 || n_target <= 0 || local <= 0.0)
    return out;

  double d = total / n_target;
  double offset = prn(&seed) * d;
  double end = start + local;

  int64_t k_lo = static_cast<int64_t>(std::ceil((start - offset) / d));
  int64_t k_hi = static_cast<int64_t>(std::ceil((end - offset) / d));
  if (mpi::rank == first_nonempty)
    k_lo = 0;
  if (mpi::rank == last_nonempty)
    k_hi = n_target;
  k_lo = std::max<int64_t>(k_lo, 0);
  k_hi = std::min<int64_t>(k_hi, n_target);

  out.reserve(std::max<int64_t>(k_hi - k_lo, 0));
  size_t j = 0;
  for (int64_t k = k_lo; k < k_hi; ++k) {
    double x = offset + k * d - start;
    while (j + 1 < bank.size() && cum[j] <= x)
      ++j;
    T site = bank[j];
    double I = imp(bank[j]);
    site.wgt = bank[j].wgt * d / I;
    out.push_back(site);
  }
  return out;
}

//! Comb a bank that is held in full (identically) on every rank and return
//! this rank's even share of the result.
template<typename T, typename F>
vector<T> comb_replicated(
  const vector<T>& bank, int64_t n_target, uint64_t seed, F imp)
{
  vector<T> out;
  if (bank.empty() || n_target <= 0)
    return out;
  vector<double> cum(bank.size());
  double total = 0.0;
  for (size_t j = 0; j < bank.size(); ++j) {
    total += imp(bank[j]);
    cum[j] = total;
  }
  if (total <= 0.0)
    return out;
  double d = total / n_target;
  double offset = prn(&seed) * d;
  auto split = even_split(n_target);
  int64_t k_lo = split[mpi::rank];
  int64_t k_hi = split[mpi::rank + 1];
  // First site whose cumulative importance exceeds the first tooth
  size_t j = std::upper_bound(cum.begin(), cum.end(), offset + k_lo * d) -
             cum.begin();
  j = std::min(j, bank.size() - 1);
  for (int64_t k = k_lo; k < k_hi; ++k) {
    double x = offset + k * d;
    while (j + 1 < bank.size() && cum[j] <= x)
      ++j;
    T site = bank[j];
    site.wgt = bank[j].wgt * d / imp(bank[j]);
    out.push_back(site);
  }
  return out;
}

//! Sort key for reproducibility
template<typename T>
void sort_by_key(vector<T>& bank)
{
  std::sort(bank.begin(), bank.end(), [](const T& a, const T& b) {
    return std::tie(a.parent_id, a.progeny_id) <
           std::tie(b.parent_id, b.progeny_id);
  });
}

//! Seed id for bank operations (independent of particle tracking streams)
uint64_t bank_seed(int tag)
{
  return init_seed(seed_offset() + (int64_t {1} << 31) + tag, STREAM_SOURCE);
}

//! Isotropic direction
Direction isotropic(uint64_t* seed)
{
  double mu = 2.0 * prn(seed) - 1.0;
  double phi = 2.0 * PI * prn(seed);
  double s = std::sqrt(1.0 - mu * mu);
  return {mu, s * std::cos(phi), s * std::sin(phi)};
}

//! Sample the energy (CE: eV; MG: group) of a delayed neutron emitted by a
//! precursor
double sample_delayed_energy(const PrecursorSite& c, uint64_t* seed)
{
  if (settings::run_CE) {
    const auto& nuc = data::nuclides[c.nuclide];
    const auto& rx = *nuc->reactions_[nuc->reaction_index_[c.mt]];
    int neutron = ParticleType::neutron().transport_index();
    double E, mu;
    for (int n = 0; n < MAX_SAMPLE; ++n) {
      rx.products_[c.delayed_group].sample(c.E_in, E, mu, seed);
      if (E < data::energy_max[neutron])
        return E;
    }
    fatal_error("Resampled delayed energy maximum number of times for " +
                nuc->name_);
  } else {
    const auto& xs = data::mg.macro_xs_[c.nuclide].get_xsdata()[c.mt];
    int dg = c.delayed_group - 1;
    int gin = static_cast<int>(c.E_in);
    double xi = prn(seed);
    double prob = 0.0;
    int ng = data::mg.num_energy_groups_;
    for (int g = 0; g < ng; ++g) {
      prob += xs.chi_delayed(0, dg, gin, g);
      if (xi < prob)
        return g;
    }
    return ng - 1;
  }
  return 0.0;
}

//------------------------------------------------------------------------------
// HDF5 I/O of the initial condition
//------------------------------------------------------------------------------

struct NeutronRecord {
  double x, y, z, u, v, w, E, time, wgt;
  int delayed_group;
};

struct PrecursorRecord {
  double x, y, z, wgt, time, decay_rate, E_in;
  int delayed_group, nuclide, mt;
};

hid_t neutron_h5type()
{
  hid_t t = H5Tcreate(H5T_COMPOUND, sizeof(NeutronRecord));
  H5Tinsert(t, "x", HOFFSET(NeutronRecord, x), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "y", HOFFSET(NeutronRecord, y), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "z", HOFFSET(NeutronRecord, z), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "u", HOFFSET(NeutronRecord, u), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "v", HOFFSET(NeutronRecord, v), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "w", HOFFSET(NeutronRecord, w), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "E", HOFFSET(NeutronRecord, E), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "time", HOFFSET(NeutronRecord, time), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "wgt", HOFFSET(NeutronRecord, wgt), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "delayed_group", HOFFSET(NeutronRecord, delayed_group),
    H5T_NATIVE_INT);
  return t;
}

hid_t precursor_h5type()
{
  hid_t t = H5Tcreate(H5T_COMPOUND, sizeof(PrecursorRecord));
  H5Tinsert(t, "x", HOFFSET(PrecursorRecord, x), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "y", HOFFSET(PrecursorRecord, y), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "z", HOFFSET(PrecursorRecord, z), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "wgt", HOFFSET(PrecursorRecord, wgt), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "time", HOFFSET(PrecursorRecord, time), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "decay_rate", HOFFSET(PrecursorRecord, decay_rate),
    H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "E_in", HOFFSET(PrecursorRecord, E_in), H5T_NATIVE_DOUBLE);
  H5Tinsert(t, "delayed_group", HOFFSET(PrecursorRecord, delayed_group),
    H5T_NATIVE_INT);
  H5Tinsert(
    t, "nuclide", HOFFSET(PrecursorRecord, nuclide), H5T_NATIVE_INT);
  H5Tinsert(t, "mt", HOFFSET(PrecursorRecord, mt), H5T_NATIVE_INT);
  return t;
}

template<typename R>
void write_records(hid_t file, const char* name, const vector<R>& rec,
  hid_t type)
{
  hsize_t dims[] {rec.size()};
  hid_t space = H5Screate_simple(1, dims, nullptr);
  hid_t dset = H5Dcreate(
    file, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (!rec.empty())
    H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, rec.data());
  H5Dclose(dset);
  H5Sclose(space);
}

template<typename R>
vector<R> read_records(hid_t file, const char* name, hid_t type)
{
  vector<R> rec;
  if (!object_exists(file, name))
    return rec;
  hid_t dset = H5Dopen(file, name, H5P_DEFAULT);
  hid_t space = H5Dget_space(dset);
  hsize_t n;
  H5Sget_simple_extent_dims(space, &n, nullptr);
  rec.resize(n);
  if (n > 0)
    H5Dread(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, rec.data());
  H5Sclose(space);
  H5Dclose(dset);
  return rec;
}

void write_initial_condition()
{
  int64_t n_active = simulation::current_batch - settings::n_inactive;
  if (n_active <= 0 || !ic_rates_set) {
    warning("No active batches were run; no dynamic initial condition is "
            "written.");
    return;
  }

  // Sort for reproducibility, then gather on master
  sort_by_key(ic_neutrons);
  sort_by_key(ic_precursors);
  auto neutrons = gather_to_master(ic_neutrons);
  auto precursors = gather_to_master(ic_precursors);

  // Normalization (see IMPLEMENTATION_NOTES.md): per batch of
  // settings::n_particles fission-source neutrons (births per unit time),
  //   n   = sum(wgt*dt)            -> each sampled site has weight
  //                                   1/(rate_n * n_active)
  //   C_i = sum(P_i) / lambda_i    -> each sampled site has weight
  //                                   1/(rate_p * n_active * lambda_i)
  double total_time = global_sum(ic_sum_time_active) / n_active;
  double total_prod = global_sum(ic_sum_prod_active) / n_active;
  if (!mpi::master)
    return;

  double wn = 1.0 / (ic_rate_n * n_active);
  double wp = 1.0 / (ic_rate_p * n_active);

  vector<NeutronRecord> nrec(neutrons.size());
  for (size_t i = 0; i < neutrons.size(); ++i) {
    const auto& s = neutrons[i];
    nrec[i] = {s.r.x, s.r.y, s.r.z, s.u.x, s.u.y, s.u.z, s.E, 0.0, wn, 0};
  }

  // Nuclide names (CE) or material IDs (MG) so that the file can be read by a
  // model with a different ordering
  std::string names;
  vector<PrecursorRecord> prec(precursors.size());
  for (size_t i = 0; i < precursors.size(); ++i) {
    const auto& c = precursors[i];
    int id = settings::run_CE ? c.nuclide : model::materials[c.nuclide]->id();
    prec[i] = {c.r.x, c.r.y, c.r.z, wp / c.decay_rate, 0.0, c.decay_rate,
      c.E_in, c.delayed_group, id, c.mt};
  }
  if (settings::run_CE) {
    for (size_t i = 0; i < data::nuclides.size(); ++i) {
      if (i > 0)
        names += " ";
      names += data::nuclides[i]->name_;
    }
  }

  std::string filename = settings::path_output + settings::dynamic_ic_file;
  hid_t file = file_open(filename, 'w');
  write_attribute(file, "filetype", "dynamic_initial_condition");
  write_attribute(file, "energy_mode", settings::run_CE ? "continuous-energy"
                                                         : "multi-group");
  // Best estimate of k (combined estimator when available)
  double k_comb[2] {simulation::keff, 0.0};
  if (simulation::current_batch - settings::n_inactive > 3)
    openmc_get_keff(k_comb);
  write_attribute(file, "keff", k_comb[0]);
  write_attribute(file, "keff_std", k_comb[1]);
  write_attribute(file, "n_particles", settings::n_particles);
  write_attribute(file, "n_active", n_active);
  write_attribute(file, "neutron_time_weight", total_time);
  write_attribute(file, "delayed_production", total_prod);
  write_attribute(file, "nuclides", names);
  hid_t nt = neutron_h5type();
  hid_t pt = precursor_h5type();
  write_records(file, "neutrons", nrec, nt);
  write_records(file, "precursors", prec, pt);
  H5Tclose(nt);
  H5Tclose(pt);
  file_close(file);

  double sum_n = 0.0, sum_c = 0.0, sum_lc = 0.0;
  for (const auto& r : nrec)
    sum_n += r.wgt;
  for (const auto& r : prec) {
    sum_c += r.wgt;
    sum_lc += r.wgt * r.decay_rate;
  }
  write_message(fmt::format("Wrote dynamic initial condition {} with {} "
                            "neutrons and {} precursors",
                  filename, nrec.size(), prec.size()),
    5);
  write_message(fmt::format(" Neutron population  n = {:.6e} (expected {:.6e})",
                  sum_n, total_time),
    5);
  write_message(fmt::format(" Precursors          C = {:.6e}, lambda*C = "
                            "{:.6e} (expected {:.6e})",
                  sum_c, sum_lc, total_prod),
    5);
}

void load_initial_condition()
{
  if (ic_loaded)
    return;
  ic_loaded = true;
  if (settings::dynamic_ic_file.empty())
    return;

  std::string filename = settings::dynamic_ic_file;
  if (!file_exists(filename))
    fatal_error("Dynamic initial condition file '" + filename +
                "' does not exist.");
  hid_t file = file_open(filename, 'r');
  if (attribute_exists(file, "keff"))
    read_attribute(file, "keff", ic_file_keff);
  std::string names;
  if (attribute_exists(file, "nuclides"))
    read_attribute(file, "nuclides", names);
  hid_t nt = neutron_h5type();
  hid_t pt = precursor_h5type();
  auto nrec = read_records<NeutronRecord>(file, "neutrons", nt);
  auto prec = read_records<PrecursorRecord>(file, "precursors", pt);
  H5Tclose(nt);
  H5Tclose(pt);
  file_close(file);

  // Map nuclide indices in the file to indices in this model
  vector<std::string> name_list;
  {
    std::istringstream iss(names);
    std::string s;
    while (iss >> s)
      name_list.push_back(s);
  }

  ic_file_neutrons.resize(nrec.size());
  for (size_t i = 0; i < nrec.size(); ++i) {
    const auto& r = nrec[i];
    SourceSite s;
    s.r = {r.x, r.y, r.z};
    s.u = {r.u, r.v, r.w};
    s.E = r.E;
    s.time = r.time;
    s.wgt = r.wgt;
    s.delayed_group = r.delayed_group;
    s.particle = ParticleType::neutron();
    s.parent_id = 0;
    s.progeny_id = i;
    ic_file_neutrons[i] = s;
  }

  ic_file_precursors.resize(prec.size());
  for (size_t i = 0; i < prec.size(); ++i) {
    const auto& r = prec[i];
    PrecursorSite c;
    c.r = {r.x, r.y, r.z};
    c.wgt = r.wgt;
    c.time = r.time;
    c.decay_rate = r.decay_rate;
    c.E_in = r.E_in;
    c.delayed_group = r.delayed_group;
    c.mt = r.mt;
    if (settings::run_CE) {
      if (r.nuclide < 0 || r.nuclide >= name_list.size())
        fatal_error("Invalid nuclide index in dynamic initial condition.");
      auto it = data::nuclide_map.find(name_list[r.nuclide]);
      if (it == data::nuclide_map.end())
        fatal_error("Nuclide " + name_list[r.nuclide] +
                    " of the dynamic initial condition is not present in "
                    "the model.");
      c.nuclide = it->second;
    } else {
      auto it = model::material_map.find(r.nuclide);
      if (it == model::material_map.end())
        fatal_error(fmt::format("Material {} of the dynamic initial "
                                "condition is not present in the model.",
          r.nuclide));
      c.nuclide = it->second;
    }
    c.parent_id = 0;
    c.progeny_id = i;
    ic_file_precursors[i] = c;
  }

  write_message(fmt::format("Read dynamic initial condition {}: {} neutrons, "
                            "{} precursors, keff = {:.6f}",
                  filename, ic_file_neutrons.size(), ic_file_precursors.size(),
                  ic_file_keff),
    5);
}

//! Importance used to comb precursors: expected emission over the next step
double precursor_importance(const PrecursorSite& c, double dt)
{
  return c.wgt * (-std::expm1(-c.decay_rate * dt));
}

void write_results()
{
  if (!mpi::master || n_replicas_done == 0)
    return;
  std::string filename = settings::path_output + settings::dynamic_output;
  hid_t file = file_open(filename, 'w');
  write_attribute(file, "filetype", "dynamic");
  std::string cols;
  for (int i = 0; i < N_RESULT_COLUMNS; ++i) {
    if (i > 0)
      cols += " ";
    cols += i < BASE_COLUMNS.size()
              ? BASE_COLUMNS[i]
              : fmt::format("precursor_weight_{}", i - BASE_COLUMNS.size() + 1);
  }
  write_attribute(file, "columns", cols);
  write_attribute(file, "keff", simulation::keff);
  write_dataset(file, "times", settings::dynamic_times);

  hsize_t dims[] {static_cast<hsize_t>(n_replicas_done),
    static_cast<hsize_t>(n_steps()), N_RESULT_COLUMNS};
  hid_t space = H5Screate_simple(3, dims, nullptr);
  hid_t dset = H5Dcreate(file, "results", H5T_NATIVE_DOUBLE, space,
    H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(
    dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, results.data());
  H5Dclose(dset);
  H5Sclose(space);

  hsize_t dims2[] {static_cast<hsize_t>(n_replicas_done), 3};
  space = H5Screate_simple(2, dims2, nullptr);
  dset = H5Dcreate(file, "initial", H5T_NATIVE_DOUBLE, space, H5P_DEFAULT,
    H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
    initial_state.data());
  H5Dclose(dset);
  H5Sclose(space);
  file_close(file);
}

} // namespace

//==============================================================================
// Public functions
//==============================================================================

bool transient_on()
{
  return settings::dynamic_on && settings::run_mode == RunMode::FIXED_SOURCE;
}

bool ic_on()
{
  return settings::dynamic_on && settings::run_mode == RunMode::EIGENVALUE;
}

int64_t seed_offset()
{
  // Every (replica, step) pair gets its own block of 2^32 particle seeds
  int64_t counter =
    static_cast<int64_t>(std::max(replica_index, 0)) * (n_steps() + 1) +
    step_index + 1;
  return counter << 32;
}

void check_settings()
{
  if (!settings::dynamic_on)
    return;

  if (settings::run_mode == RunMode::EIGENVALUE) {
    if (settings::dynamic_n_neutrons < 0)
      settings::dynamic_n_neutrons = settings::n_particles;
    if (settings::dynamic_n_precursors < 0)
      settings::dynamic_n_precursors = settings::n_particles;
    if (settings::dynamic_ic_file.empty())
      settings::dynamic_ic_file = "initial_condition.h5";
    if (settings::n_inactive < 1)
      fatal_error("Writing a dynamic initial condition requires at least one "
                  "inactive batch.");
  } else if (settings::run_mode == RunMode::FIXED_SOURCE) {
    auto& t = settings::dynamic_times;
    if (t.size() < 2)
      fatal_error("Dynamic mode requires at least two census times.");
    for (size_t i = 1; i < t.size(); ++i) {
      if (!(t[i] > t[i - 1]))
        fatal_error("Dynamic census times must be strictly increasing.");
    }
    if (settings::event_based)
      fatal_error("Dynamic mode is not implemented for event-based transport.");
    if (settings::use_shared_secondary_bank)
      fatal_error(
        "Dynamic mode is not implemented with the shared secondary bank.");
    if (!settings::create_fission_neutrons)
      fatal_error("Dynamic mode requires create_fission_neutrons = true.");
    if (settings::dynamic_n_neutrons < 0)
      settings::dynamic_n_neutrons = settings::n_particles;
    if (settings::dynamic_n_precursors < 0)
      settings::dynamic_n_precursors = settings::dynamic_n_neutrons;
  } else {
    settings::dynamic_on = false;
  }
}

//------------------------------------------------------------------------------
// Initial-condition writer hooks (eigenvalue)
//------------------------------------------------------------------------------

void ic_score_track(Particle& p, double distance, double dt)
{
  double tw = p.wgt() * dt;
  ic_acc_time += tw;
  if (!ic_rates_set || simulation::current_batch <= settings::n_inactive)
    return;

  double m = tw * ic_rate_n;
  HashRng rng(ic_key(p) * 0x100000001B3ULL ^
              (static_cast<uint64_t>(p.n_event()) << 1));
  int n = static_cast<int>(m);
  if (rng.next() < m - n)
    ++n;
  for (int j = 0; j < n; ++j) {
    SourceSite s;
    // Uniform position on the segment that just ended at p.r()
    s.r = p.r() - p.u() * (distance * rng.next());
    s.u = p.u();
    s.E = settings::run_CE ? p.E() : p.g();
    s.time = 0.0;
    s.wgt = 1.0;
    s.particle = ParticleType::neutron();
    s.parent_id = ic_key(p);
    s.progeny_id = static_cast<int64_t>(p.n_event()) * 64 + std::min(j, 63);
#pragma omp critical(dynamic_ic_neutrons)
    ic_neutrons.push_back(s);
  }
}

namespace {

void ic_bank_precursors(Particle& p, const double* P, const double* lambda,
  int n_groups, int nuclide, int mt, double E_in)
{
  double Ptot = 0.0;
  for (int g = 0; g < n_groups; ++g)
    Ptot += P[g];
  ic_acc_prod += Ptot;
  if (!ic_rates_set || simulation::current_batch <= settings::n_inactive ||
      Ptot <= 0.0)
    return;

  // Number of sites ~ production rate; group sampled proportional to P_g;
  // the site then represents C_g = P_g/lambda_g, hence weight 1/lambda_g
  // (times the global normalization applied when the file is written).
  double m = Ptot * ic_rate_p;
  HashRng rng(ic_key(p) * 0xC2B2AE3D27D4EB4FULL ^
              (static_cast<uint64_t>(p.n_event()) << 1) ^ 1ULL);
  int n = static_cast<int>(m);
  if (rng.next() < m - n)
    ++n;
  for (int j = 0; j < n; ++j) {
    double xi = rng.next() * Ptot;
    int g = 0;
    double c = P[0];
    while (xi >= c && g < n_groups - 1)
      c += P[++g];
    PrecursorSite s;
    s.r = p.r();
    s.wgt = 1.0 / lambda[g];
    s.time = 0.0;
    s.decay_rate = lambda[g];
    s.E_in = E_in;
    s.delayed_group = g + 1;
    s.nuclide = nuclide;
    s.mt = mt;
    s.parent_id = ic_key(p);
    s.progeny_id = static_cast<int64_t>(p.n_event()) * 64 + std::min(j, 63);
#pragma omp critical(dynamic_ic_precursors)
    ic_precursors.push_back(s);
  }
}

} // namespace

void ic_score_collision_ce(Particle& p, int i_nuclide, const Reaction& rx)
{
  const auto& nuc = data::nuclides[i_nuclide];
  int ng = nuc->n_precursor_;
  if (ng == 0 || rx.products_.size() <= static_cast<size_t>(ng))
    return;
  double E = p.E();
  double nu_t = nuc->nu(E, Nuclide::EmissionMode::total);
  const auto& micro = p.neutron_xs(i_nuclide);
  if (nu_t <= 0.0 || micro.total <= 0.0)
    return;

  // Collision estimate of the delayed-neutron production rate in group g:
  //   P_g = wgt/k * (nu*sigma_f/sigma_t)_nuc * nu_d,g / nu_t
  // (the nuclide is sampled with probability Sigma_t,nuc/Sigma_t)
  double f = p.wgt() / simulation::keff * micro.nu_fission / micro.total / nu_t;
  double P[MAX_DELAYED_GROUPS] {0.0};
  double lambda[MAX_DELAYED_GROUPS] {0.0};
  ng = std::min(ng, MAX_DELAYED_GROUPS);
  for (int g = 0; g < ng; ++g) {
    const auto& prod = rx.products_[g + 1];
    P[g] = f * (*prod.yield_)(E);
    lambda[g] = prod.decay_rate_;
    if (lambda[g] <= 0.0)
      P[g] = 0.0;
  }
  ic_bank_precursors(p, P, lambda, ng, i_nuclide, rx.mt_, E);
}

void ic_score_collision_mg(Particle& p)
{
  int ng = data::mg.num_delayed_groups_;
  if (ng == 0 || p.macro_xs().total <= 0.0)
    return;
  auto& mx = data::mg.macro_xs_[p.material()];
  int t = p.mg_xs_cache().t;
  int a = p.mg_xs_cache().a;
  double P[MAX_DELAYED_GROUPS] {0.0};
  double lambda[MAX_DELAYED_GROUPS] {0.0};
  ng = std::min(ng, MAX_DELAYED_GROUPS);
  double f = p.wgt() / simulation::keff * p.density_mult() / p.macro_xs().total;
  for (int g = 0; g < ng; ++g) {
    P[g] = f * mx.get_xs(MgxsType::DELAYED_NU_FISSION, p.g(), nullptr, nullptr,
                 &g, t, a);
    lambda[g] =
      mx.get_xs(MgxsType::DECAY_RATE, 0, nullptr, nullptr, &g, t, a);
    if (lambda[g] <= 0.0)
      P[g] = 0.0;
  }
  ic_bank_precursors(p, P, lambda, ng, p.material(), t, p.g());
}

void ic_finalize_batch()
{
  if (!ic_on())
    return;
  double T = 0.0, Q = 0.0;
#pragma omp parallel reduction(+ : T, Q)
  {
    T += ic_acc_time;
    Q += ic_acc_prod;
    ic_acc_time = 0.0;
    ic_acc_prod = 0.0;
  }
  T = global_sum(T);
  Q = global_sum(Q);
  int n_active = settings::n_batches - settings::n_inactive;
  if (simulation::current_batch <= settings::n_inactive) {
    // Rates used during the active batches (from the latest inactive batch)
    ic_rate_n = (T > 0.0) ? settings::dynamic_n_neutrons / (n_active * T) : 0.0;
    ic_rate_p =
      (Q > 0.0) ? settings::dynamic_n_precursors / (n_active * Q) : 0.0;
    ic_rates_set = (T > 0.0);
    if (Q <= 0.0)
      ic_rate_p = 1.0; // no delayed data: nothing will be banked anyway
  } else {
    if (mpi::master) {
      ic_sum_time_active += T;
      ic_sum_prod_active += Q;
    }
  }
}

//------------------------------------------------------------------------------
// Transient hooks
//------------------------------------------------------------------------------

void transient_score_track(const Particle& p, double distance, double dt)
{
  acc_density += p.wgt() * dt;
  if (p.material() == MATERIAL_VOID)
    return;
  acc_nu_fission += p.wgt() * distance * p.macro_xs().nu_fission;
  if (settings::run_CE) {
    acc_fission += p.wgt() * distance * p.macro_xs().fission;
  } else if (p.macro_xs().nu_fission > 0.0) {
    auto& mx = data::mg.macro_xs_[p.material()];
    acc_fission +=
      p.wgt() * distance * p.density_mult() *
      mx.get_xs(MgxsType::FISSION, p.g(), p.mg_xs_cache().t, p.mg_xs_cache().a);
  }
}

void bank_census(Particle& p)
{
  SourceSite s;
  s.r = p.r();
  s.u = p.u();
  s.E = settings::run_CE ? p.E() : p.g();
  s.time = settings::dynamic_times[step_index + 1];
  s.wgt = p.wgt();
  s.delayed_group = 0;
  s.particle = ParticleType::neutron();
  s.parent_id = p.current_work();
  s.progeny_id = p.n_progeny()++;
#pragma omp critical(dynamic_census)
  new_census.push_back(s);
}

void bank_precursor(Particle& p, double wgt, int group, double decay_rate,
  int nuclide, int mt, double E_in)
{
  PrecursorSite c;
  c.r = p.r();
  c.wgt = wgt;
  c.time = settings::dynamic_times[step_index + 1];
  c.decay_rate = decay_rate;
  c.E_in = E_in;
  c.delayed_group = group;
  c.nuclide = nuclide;
  c.mt = mt;
  c.parent_id = p.current_work();
  c.progeny_id = p.n_progeny()++;
#pragma omp critical(dynamic_precursors)
  new_precursors.push_back(c);
}

//------------------------------------------------------------------------------
// Driver
//------------------------------------------------------------------------------

void begin_replica()
{
  if (replica_running)
    fatal_error("A dynamic replica is already running.");
  replica_running = true;
  replica_index = simulation::current_batch - 1;
  step_index = 0;
  census_bank.clear();
  precursor_bank.clear();
  user_time_cutoff =
    settings::time_cutoff[ParticleType::neutron().transport_index()];
  user_n_particles = settings::n_particles;

  load_initial_condition();

  // Fission yields are divided by k (default: k of the eigenvalue run that
  // produced the initial condition, so that the initial state is stationary)
  if (settings::dynamic_keff > 0.0) {
    simulation::keff = settings::dynamic_keff;
  } else if (!settings::dynamic_ic_file.empty()) {
    simulation::keff = ic_file_keff;
  } else {
    simulation::keff = 1.0;
  }

  const auto& t = settings::dynamic_times;
  double dt0 = t[1] - t[0];
  int64_t N = settings::dynamic_n_neutrons;
  int64_t M = settings::dynamic_n_precursors;
  step_index = -1; // seeds for the initial sampling
  uint64_t seed_n = bank_seed(1);
  uint64_t seed_p = bank_seed(2);
  step_index = 0;

  double scale = 1.0;
  if (!ic_file_neutrons.empty()) {
    double wtot = 0.0;
    for (const auto& s : ic_file_neutrons)
      wtot += s.wgt;
    scale = N / wtot;
    census_bank = comb_replicated(
      ic_file_neutrons, N, seed_n, [](const SourceSite& s) { return s.wgt; });
    for (auto& s : census_bank) {
      s.wgt *= scale;
      s.time = t[0];
    }
    precursor_bank = comb_replicated(
      ic_file_precursors, M, seed_p, [dt0](const PrecursorSite& c) {
        return precursor_importance(c, dt0);
      });
    for (auto& c : precursor_bank) {
      c.wgt *= scale;
      c.time = t[0];
    }
  } else {
    // No initial condition file: N neutrons from the external source at t_0
    auto split = even_split(N);
    for (int64_t i = split[mpi::rank]; i < split[mpi::rank + 1]; ++i) {
      uint64_t seed = init_seed(seed_offset() + i, STREAM_SOURCE);
      SourceSite s = sample_external_source(&seed);
      s.time = t[0];
      s.parent_id = 0;
      s.progeny_id = i;
      census_bank.push_back(s);
    }
  }

  double wn = 0.0, wc = 0.0, lc = 0.0;
  for (const auto& s : census_bank)
    wn += s.wgt;
  for (const auto& c : precursor_bank) {
    wc += c.wgt;
    lc += c.wgt * c.decay_rate;
  }
  W0 = global_sum(wn);
  wc = global_sum(wc);
  lc = global_sum(lc);
  if (W0 <= 0.0)
    fatal_error("Dynamic mode: initial neutron population has zero weight.");

  // Tallies are normalized by the initial neutron weight of the replica
  simulation::total_weight = mpi::master ? W0 : 0.0;

  results.resize(
    static_cast<size_t>(replica_index + 1) * n_steps() * N_RESULT_COLUMNS, 0.0);
  initial_state.resize(static_cast<size_t>(replica_index + 1) * 3, 0.0);
  initial_state[replica_index * 3 + 0] = 1.0;
  initial_state[replica_index * 3 + 1] = wc / W0;
  initial_state[replica_index * 3 + 2] = lc / W0;

  if (mpi::master && settings::verbosity >= 6) {
    write_message(fmt::format(" Replica {}: N(t0) = {:.6e}, C(t0)/N = {:.6e}, "
                              "lambda*C/N = {:.6e} 1/s, keff = {:.6f}",
                    replica_index + 1, W0, wc / W0, lc / W0, simulation::keff),
      6);
  }
}

bool step()
{
  if (!replica_running)
    fatal_error("No dynamic replica is running.");
  if (step_index >= n_steps())
    return true;

  auto wall_start = std::chrono::steady_clock::now();
  const auto& t = settings::dynamic_times;
  double t0 = t[step_index];
  double t1 = t[step_index + 1];
  double dt = t1 - t0;
  int neutron = ParticleType::neutron().transport_index();

  // ---------------------------------------------------------------------------
  // 1. Source = census neutrons + one forced delayed neutron per precursor.
  //    The emission time is sampled from the truncated exponential on
  //    [t0, t1], so the emitted weight w*(1-exp(-lambda*dt)) has no
  //    time-sampling variance; the precursor keeps w*exp(-lambda*dt).
  vector<SourceSite> source = std::move(census_bank);
  census_bank.clear();
  double delayed_weight = 0.0;
  int64_t offset = exclusive_scan(precursor_bank.size());
  for (size_t j = 0; j < precursor_bank.size(); ++j) {
    auto& c = precursor_bank[j];
    uint64_t seed = init_seed(
      seed_offset() + (int64_t {1} << 30) + offset + j, STREAM_SOURCE);
    double x = c.decay_rate * dt;
    double p_decay = -std::expm1(-x); // 1 - exp(-lambda*dt)
    SourceSite s;
    s.r = c.r;
    s.u = isotropic(&seed);
    s.E = sample_delayed_energy(c, &seed);
    double tau = -std::log1p(-prn(&seed) * p_decay) / c.decay_rate;
    s.time = std::min(t0 + tau, t1 - 1e-12 * dt);
    s.wgt = c.wgt * p_decay;
    s.delayed_group = c.delayed_group;
    s.particle = ParticleType::neutron();
    delayed_weight += s.wgt;
    source.push_back(s);

    c.wgt *= std::exp(-x);
    c.time = t1;
  }

  // ---------------------------------------------------------------------------
  // 2. Load balance and set up the source bank for transport
  rebalance(source);
  int64_t n_source = global_sum(static_cast<int64_t>(source.size()));
  double source_weight = 0.0;
  for (const auto& s : source)
    source_weight += s.wgt;
  source_weight = global_sum(source_weight);
  delayed_weight = global_sum(delayed_weight);
  settings::n_particles = std::max<int64_t>(n_source, 1);
  calculate_work(n_source);
  simulation::source_bank = std::move(source);

  // ---------------------------------------------------------------------------
  // 3. Transport until t1
  settings::time_cutoff[neutron] = std::min(t1, user_time_cutoff);
  new_census.clear();
  new_precursors.clear();
#pragma omp parallel
  {
    acc_fission = 0.0;
    acc_nu_fission = 0.0;
    acc_density = 0.0;
  }
  if (n_source > 0) {
    initialize_generation();
    simulation::time_transport.start();
    transport_history_based();
    simulation::time_transport.stop();
    finalize_generation();
  }
  settings::time_cutoff[neutron] = user_time_cutoff;
  simulation::source_bank.clear();

  double fis = 0.0, nufis = 0.0, dens = 0.0;
#pragma omp parallel reduction(+ : fis, nufis, dens)
  {
    fis += acc_fission;
    nufis += acc_nu_fission;
    dens += acc_density;
  }
  fis = global_sum(fis);
  nufis = global_sum(nufis);
  dens = global_sum(dens);

  // ---------------------------------------------------------------------------
  // 4. Collect census neutrons and new precursors (sorted for reproducibility)
  sort_by_key(new_census);
  sort_by_key(new_precursors);
  precursor_bank.insert(
    precursor_bank.end(), new_precursors.begin(), new_precursors.end());
  new_precursors.clear();

  double wn = 0.0;
  for (const auto& s : new_census)
    wn += s.wgt;
  double wg[MAX_DELAYED_GROUPS] {0.0};
  double wc = 0.0, lc = 0.0;
  for (const auto& c : precursor_bank) {
    wc += c.wgt;
    lc += c.wgt * c.decay_rate;
    int g = std::min(std::max(c.delayed_group, 1), MAX_DELAYED_GROUPS) - 1;
    wg[g] += c.wgt;
  }
  wn = global_sum(wn);
  wc = global_sum(wc);
  lc = global_sum(lc);
#ifdef OPENMC_MPI
  MPI_Allreduce(MPI_IN_PLACE, wg, MAX_DELAYED_GROUPS, MPI_DOUBLE, MPI_SUM,
    mpi::intracomm);
#endif
  int64_t n_census = global_sum(static_cast<int64_t>(new_census.size()));
  int64_t n_prec = global_sum(static_cast<int64_t>(precursor_bank.size()));

  // ---------------------------------------------------------------------------
  // 5. Population control: comb neutrons (importance = weight) and precursors
  //    (importance = expected emission in the next step) separately
  if (step_index + 1 < n_steps()) {
    double dt_next = t[step_index + 2] - t1;
    census_bank = comb(new_census, settings::dynamic_n_neutrons, bank_seed(1),
      [](const SourceSite& s) { return s.wgt; });
    precursor_bank =
      comb(precursor_bank, settings::dynamic_n_precursors, bank_seed(2),
        [dt_next](const PrecursorSite& c) {
          return precursor_importance(c, dt_next);
        });
    rebalance(census_bank);
    rebalance(precursor_bank);
    // Reset sort keys
    for (size_t i = 0; i < census_bank.size(); ++i) {
      census_bank[i].parent_id = 0;
      census_bank[i].progeny_id = i;
    }
  } else {
    census_bank = std::move(new_census);
  }
  new_census.clear();

  // ---------------------------------------------------------------------------
  // 6. Record results
  double wall = std::chrono::duration<double>(
    std::chrono::steady_clock::now() - wall_start)
                  .count();
  double* row = &results[(static_cast<size_t>(replica_index) * n_steps() +
                           step_index) *
                         N_RESULT_COLUMNS];
  row[0] = t0;
  row[1] = t1;
  row[2] = n_source;
  row[3] = source_weight / W0;
  row[4] = delayed_weight / W0;
  row[5] = wn / W0;
  row[6] = wc / W0;
  row[7] = fis / dt / W0;
  row[8] = nufis / dt / W0;
  row[9] = dens / dt / W0;
  row[10] = n_census;
  row[11] = n_prec;
  row[12] = wall;
  row[13] = lc / W0;
  for (int g = 0; g < MAX_DELAYED_GROUPS; ++g)
    row[14 + g] = wg[g] / W0;

  if (mpi::master && settings::verbosity >= 6) {
    write_message(
      fmt::format("  step {:4d}  t = [{:.4e}, {:.4e}] s  n = {:.5e}  "
                  "C = {:.5e}  F = {:.5e}  ({} src, {:.2f} s)",
        step_index + 1, t0, t1, row[5], row[6], row[7], n_source, wall),
      6);
  }

  ++step_index;
  return step_index >= n_steps();
}

void end_replica()
{
  if (!replica_running)
    fatal_error("No dynamic replica is running.");
  while (step_index < n_steps())
    step();
  replica_running = false;
  n_replicas_done = replica_index + 1;
  settings::n_particles = user_n_particles;
  calculate_work(settings::n_particles);
  census_bank.clear();
  precursor_bank.clear();
  // total_weight may have been touched by nothing else, but make sure the
  // normalization used by accumulate_tallies is W0
  simulation::total_weight = mpi::master ? W0 : 0.0;
}

void finalize()
{
  if (ic_on()) {
    write_initial_condition();
  } else if (transient_on()) {
    write_results();
  }
}

void free_memory()
{
  census_bank.clear();
  precursor_bank.clear();
  new_census.clear();
  new_precursors.clear();
  results.clear();
  initial_state.clear();
  n_replicas_done = 0;
  replica_index = -1;
  replica_running = false;
  step_index = 0;
  ic_loaded = false;
  ic_file_neutrons.clear();
  ic_file_precursors.clear();
  ic_file_keff = 1.0;
  ic_neutrons.clear();
  ic_precursors.clear();
  ic_rates_set = false;
  ic_rate_n = 0.0;
  ic_rate_p = 0.0;
  ic_sum_time_active = 0.0;
  ic_sum_prod_active = 0.0;
}

} // namespace dynamic

//==============================================================================
// C API
//==============================================================================

extern "C" int openmc_dynamic_begin_replica()
{
  if (!simulation::initialized) {
    set_errmsg("Simulation has not been initialized yet.");
    return OPENMC_E_ALLOCATE;
  }
  if (!dynamic::transient_on()) {
    set_errmsg("Dynamic mode is not enabled (fixed source run with a "
               "<dynamic> element is required).");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  initialize_batch();
  dynamic::begin_replica();
  return 0;
}

extern "C" int openmc_dynamic_step(int* done)
{
  if (!dynamic::transient_on()) {
    set_errmsg("Dynamic mode is not enabled.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  bool d = dynamic::step();
  if (done)
    *done = d ? 1 : 0;
  return 0;
}

extern "C" int openmc_dynamic_end_replica(int* status)
{
  if (!dynamic::transient_on()) {
    set_errmsg("Dynamic mode is not enabled.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  dynamic::end_replica();
  finalize_batch();
  if (status) {
    if (simulation::current_batch >= settings::n_max_batches) {
      *status = STATUS_EXIT_MAX_BATCH;
    } else if (simulation::satisfy_triggers) {
      *status = STATUS_EXIT_ON_TRIGGER;
    } else {
      *status = STATUS_EXIT_NORMAL;
    }
  }
  return 0;
}

extern "C" int openmc_dynamic_state(int* replica, int* step, int* n_steps,
  double* t_start, double* t_end)
{
  using namespace dynamic;
  int ns = static_cast<int>(settings::dynamic_times.size()) - 1;
  if (replica)
    *replica = dynamic::replica_index;
  if (step)
    *step = dynamic::step_index;
  if (n_steps)
    *n_steps = ns;
  int s = std::min(dynamic::step_index, std::max(ns - 1, 0));
  if (t_start)
    *t_start = ns > 0 ? settings::dynamic_times[s] : 0.0;
  if (t_end)
    *t_end = ns > 0 ? settings::dynamic_times[s + 1] : 0.0;
  return 0;
}

extern "C" int openmc_dynamic_results(
  double** data, int* n_replicas, int* n_steps, int* n_columns)
{
  int ns = static_cast<int>(settings::dynamic_times.size()) - 1;
  *n_steps = ns;
  *n_columns = dynamic::N_RESULT_COLUMNS;
  *n_replicas = (ns > 0 && dynamic::N_RESULT_COLUMNS > 0)
                  ? static_cast<int>(dynamic::results.size() /
                                     (ns * dynamic::N_RESULT_COLUMNS))
                  : 0;
  *data = dynamic::results.data();
  return 0;
}

extern "C" int openmc_dynamic_initial(double** data, int* n_replicas)
{
  *n_replicas = static_cast<int>(dynamic::initial_state.size() / 3);
  *data = dynamic::initial_state.data();
  return 0;
}

} // namespace openmc
