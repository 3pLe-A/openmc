//! \file dynamic.h
//! \brief Direct time-dependent ("dynamic") Monte Carlo
//!
//! Research prototype of the Sjenitzer--Hoogenboom dynamic Monte Carlo method
//! (B.L. Sjenitzer and J.E. Hoogenboom, Nucl. Sci. Eng. 175 (2013) 94-107),
//! following the design discussed in openmc-dev/openmc issue #2897.
//!
//! Two pieces:
//!
//!  1. Initial-condition writer (eigenvalue mode with a <dynamic> element in
//!     settings.xml): during active batches, neutrons in flight are sampled
//!     along tracks with probability proportional to wgt*dt (so that the
//!     sample is distributed like n = phi/v) and delayed-neutron precursors are
//!     sampled at collisions in fissionable material with C_i = P_i/lambda_i,
//!     P_i being the collision estimate of the group-i delayed-neutron
//!     production rate. Both banks are written to an HDF5 file.
//!
//!  2. Transient solver (fixed-source mode with a <dynamic> element): time is
//!     divided by census times t_0 < t_1 < ... < t_N. In each step, neutrons
//!     are tracked until they reach the next census time (where they are
//!     stored instead of being killed), delayed neutrons whose emission time
//!     falls after the census time become precursors, and every precursor is
//!     forced to emit one delayed neutron per step. Neutrons and precursors
//!     are combed separately at every census. A batch is one independent
//!     replica of the whole transient so that batch statistics include the
//!     step-to-step correlation.
//!
//! See IMPLEMENTATION_NOTES.md for the derivation of all weights.

#ifndef OPENMC_DYNAMIC_H
#define OPENMC_DYNAMIC_H

#include <cstdint>
#include <string>

#include "openmc/constants.h"
#include "openmc/particle_data.h"
#include "openmc/position.h"
#include "openmc/vector.h"

namespace openmc {

class Particle;
class Reaction;

//==============================================================================
//! A delayed-neutron precursor "site". The weight is the expected number of
//! delayed neutrons the precursor will still emit (i.e. the number of
//! precursor atoms in neutron-weight units), valid at the reference time.
//==============================================================================

struct PrecursorSite {
  Position r;              //!< position [cm]
  double wgt {0.0};        //!< weight at reference time
  double time {0.0};       //!< reference time [s]
  double decay_rate {0.0}; //!< decay constant lambda [1/s]
  double E_in {0.0};       //!< CE: energy of fissioning neutron [eV]; MG: group
  int delayed_group {0};   //!< delayed group (1-based)
  int nuclide {-1};        //!< CE: nuclide index; MG: material index
  int mt {0};              //!< CE: MT of fission reaction; MG: temperature index
  int64_t parent_id {0};   //!< sort key 1 (reproducibility)
  int64_t progeny_id {0};  //!< sort key 2 (reproducibility)
};

//==============================================================================
// Settings
//==============================================================================

namespace settings {

extern bool dynamic_on;              //!< <dynamic> element present?
extern vector<double> dynamic_times; //!< census times t_0 < ... < t_N [s]
extern int64_t dynamic_n_neutrons;   //!< target neutron population per census
extern int64_t dynamic_n_precursors; //!< target precursor population
extern std::string dynamic_ic_file;  //!< initial condition file (read/write)
extern double dynamic_keff; //!< divide nu by this in transient (<=0: from file)
extern std::string dynamic_output; //!< name of per-step output file

} // namespace settings

namespace dynamic {

//! Number of columns of the per-step result table (see dynamic.cpp)
constexpr int N_RESULT_COLUMNS {14 + MAX_DELAYED_GROUPS};

//! Is a transient (fixed source + <dynamic>) being run?
bool transient_on();

//! Is an initial condition being written (eigenvalue + <dynamic>)?
bool ic_on();

//! Check settings for consistency (called after reading settings.xml)
void check_settings();

//==============================================================================
// Hooks called from the transport kernel
//==============================================================================

//! Eigenvalue IC: sample neutrons in flight along a track segment
void ic_score_track(Particle& p, double distance, double dt);

//! Eigenvalue IC (CE): sample precursors at a fission collision
void ic_score_collision_ce(Particle& p, int i_nuclide, const Reaction& rx);

//! Eigenvalue IC (MG): sample precursors at a collision in fissionable
//! material
void ic_score_collision_mg(Particle& p);

//! Transient: accumulate track-length integrals (fission rate, density)
void transient_score_track(const Particle& p, double distance, double dt);

//! Transient: store a neutron that reached the census time
void bank_census(Particle& p);

//! Transient: store a precursor created by a fission event whose sampled
//! delayed-emission time lies beyond the current census time.
//! \param p Fissioning particle
//! \param wgt Weight of the delayed neutron (= weight of the precursor)
//! \param group Delayed group (1-based)
//! \param decay_rate Decay constant [1/s]
//! \param nuclide CE: nuclide index; MG: material index
//! \param mt CE: MT of fission reaction; MG: temperature index
//! \param E_in CE: incident energy; MG: incident group
void bank_precursor(Particle& p, double wgt, int group, double decay_rate,
  int nuclide, int mt, double E_in);

//==============================================================================
// Driver
//==============================================================================

//! Transient: initialise a replica (one batch)
void begin_replica();

//! Transient: run one time step; returns true when the replica is finished
bool step();

//! Transient: finish a replica
void end_replica();

//! Eigenvalue IC: per-batch bookkeeping (estimate sampling rates)
void ic_finalize_batch();

//! Called from openmc_simulation_finalize: write IC file or transient output
void finalize();

//! Free all dynamic-mode memory
void free_memory();

//! Seed offset used to make the random number streams of different steps
//! and replicas independent
int64_t seed_offset();

} // namespace dynamic
} // namespace openmc

#endif // OPENMC_DYNAMIC_H
