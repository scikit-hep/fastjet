// BSD 3-Clause License; see
// https://github.com/scikit-hep/fastjet/blob/main/LICENSE

// Columnar entry points for the fastjet-contrib jet substructure tools that
// fastjet.contrib exposes (Nsubjettiness, EnergyCorrelator*, SoftDrop).
//
// Every entry point takes the constituents of many jets as flat px/py/pz/E
// arrays plus offsets (jet j owns constituents offsets[j] .. offsets[j+1]).
// It builds its fastjet::contrib object once per call, so concurrent calls
// never share one (Njettiness keeps mutable state), and loops over the jets
// with the GIL released.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <vector>

#include <fastjet/ClusterSequence.hh>
#include <fastjet/Error.hh>
#include <fastjet/FunctionOfPseudoJet.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>
#include <fastjet/contrib/EnergyCorrelator.hh>
#include <fastjet/contrib/Nsubjettiness.hh>
#include <fastjet/contrib/SoftDrop.hh>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace fj = fastjet;
namespace fjc = fastjet::contrib;
namespace py = pybind11;
using namespace pybind11::literals;

namespace {

using array_d = py::array_t<double, py::array::c_style | py::array::forcecast>;
using array_i64 =
    py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>;
using params_t = std::vector<double>;

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

// Constituents of many jets, read from flat arrays.  The arrays are owned by
// the caller and must outlive this view.
class JetBatch {
public:
  JetBatch(const array_d &px, const array_d &py, const array_d &pz,
           const array_d &E, const array_i64 &offsets) {
    for (const auto *a : {&px, &py, &pz, &E}) {
      if (a->ndim() != 1 || a->shape(0) != px.shape(0)) {
        throw std::invalid_argument(
            "px, py, pz and E must be 1-d arrays of the same length");
      }
    }
    if (offsets.ndim() != 1 || offsets.shape(0) < 1) {
      throw std::invalid_argument("offsets must be a non-empty 1-d array");
    }
    px_ = px.data();
    py_ = py.data();
    pz_ = pz.data();
    E_ = E.data();
    offsets_ = offsets.data();
    njets_ = offsets.shape(0) - 1;
    if (offsets_[0] < 0 || offsets_[njets_] > px.shape(0)) {
      throw std::out_of_range("offsets point outside the constituent arrays");
    }
    for (py::ssize_t j = 0; j < njets_; ++j) {
      if (offsets_[j + 1] < offsets_[j]) {
        throw std::invalid_argument("offsets must be non-decreasing");
      }
    }
  }

  py::ssize_t size() const { return njets_; }

  // Fills `out` with the constituents of jet j.  Each constituent carries its
  // position inside the jet as user_index, so the result of a transformer can
  // be mapped back onto the caller's constituent records.
  void constituents(py::ssize_t j, std::vector<fj::PseudoJet> &out) const {
    out.clear();
    for (std::int64_t k = offsets_[j]; k < offsets_[j + 1]; ++k) {
      fj::PseudoJet p(px_[k], py_[k], pz_[k], E_[k]);
      p.set_user_index(static_cast<int>(k - offsets_[j]));
      out.push_back(p);
    }
  }

private:
  const double *px_, *py_, *pz_, *E_;
  const std::int64_t *offsets_;
  py::ssize_t njets_;
};

// fastjet::Error does not derive from std::exception, so pybind11 would turn
// it into an opaque "unknown exception"; surface its message instead.  (An
// Error thrown inside the FastJet shared libraries may not match this catch
// on macOS, where its type_info is not shared with this module; FastJet then
// still prints the message to stderr.)
template <typename F> void rethrow_fastjet_errors(F &&f) {
  try {
    f();
  } catch (const fj::Error &e) {
    throw std::runtime_error(e.message());
  }
}

// Evaluates `fn` on every jet.  Jets without constituents give NaN.
py::array_t<double> apply_function(const fj::FunctionOfPseudoJet<double> &fn,
                                   const JetBatch &jets) {
  py::array_t<double> out(jets.size());
  double *values = out.mutable_data();
  {
    py::gil_scoped_release release;
    rethrow_fastjet_errors([&] {
      std::vector<fj::PseudoJet> constituents;
      for (py::ssize_t j = 0; j < jets.size(); ++j) {
        jets.constituents(j, constituents);
        values[j] = constituents.empty() ? nan : fn(fj::join(constituents));
      }
    });
  }
  return out;
}

double R0_or_default(const params_t &p, std::size_t i) {
  return p.size() > i ? p[i] : fj::JetDefinition::max_allowable_R;
}

// ---------------------------------------------------------------------------
// N-subjettiness

std::unique_ptr<fjc::AxesDefinition> make_axes(const std::string &name,
                                               const params_t &p) {
  // clang-format off
  if (name == "KT_Axes") return std::make_unique<fjc::KT_Axes>();
  if (name == "CA_Axes") return std::make_unique<fjc::CA_Axes>();
  if (name == "AntiKT_Axes") return std::make_unique<fjc::AntiKT_Axes>(p.at(0));
  if (name == "HalfKT_Axes") return std::make_unique<fjc::HalfKT_Axes>();
  if (name == "WTA_KT_Axes") return std::make_unique<fjc::WTA_KT_Axes>();
  if (name == "WTA_CA_Axes") return std::make_unique<fjc::WTA_CA_Axes>();
  if (name == "WTA_HalfKT_Axes") return std::make_unique<fjc::WTA_HalfKT_Axes>();
  if (name == "GenKT_Axes") return std::make_unique<fjc::GenKT_Axes>(p.at(0), R0_or_default(p, 1));
  if (name == "WTA_GenKT_Axes") return std::make_unique<fjc::WTA_GenKT_Axes>(p.at(0), R0_or_default(p, 1));
  if (name == "GenET_GenKT_Axes") return std::make_unique<fjc::GenET_GenKT_Axes>(p.at(0), p.at(1), R0_or_default(p, 2));
  if (name == "OnePass_KT_Axes") return std::make_unique<fjc::OnePass_KT_Axes>();
  if (name == "OnePass_CA_Axes") return std::make_unique<fjc::OnePass_CA_Axes>();
  if (name == "OnePass_AntiKT_Axes") return std::make_unique<fjc::OnePass_AntiKT_Axes>(p.at(0));
  if (name == "OnePass_HalfKT_Axes") return std::make_unique<fjc::OnePass_HalfKT_Axes>();
  if (name == "OnePass_WTA_KT_Axes") return std::make_unique<fjc::OnePass_WTA_KT_Axes>();
  if (name == "OnePass_WTA_CA_Axes") return std::make_unique<fjc::OnePass_WTA_CA_Axes>();
  if (name == "OnePass_WTA_HalfKT_Axes") return std::make_unique<fjc::OnePass_WTA_HalfKT_Axes>();
  if (name == "OnePass_GenKT_Axes") return std::make_unique<fjc::OnePass_GenKT_Axes>(p.at(0), R0_or_default(p, 1));
  if (name == "OnePass_WTA_GenKT_Axes") return std::make_unique<fjc::OnePass_WTA_GenKT_Axes>(p.at(0), R0_or_default(p, 1));
  if (name == "OnePass_GenET_GenKT_Axes") return std::make_unique<fjc::OnePass_GenET_GenKT_Axes>(p.at(0), p.at(1), R0_or_default(p, 2));
  if (name == "MultiPass_Axes") return std::make_unique<fjc::MultiPass_Axes>(static_cast<unsigned int>(p.at(0)));
  if (name == "Comb_GenKT_Axes") return std::make_unique<fjc::Comb_GenKT_Axes>(static_cast<int>(p.at(0)), p.at(1), R0_or_default(p, 2));
  if (name == "Comb_WTA_GenKT_Axes") return std::make_unique<fjc::Comb_WTA_GenKT_Axes>(static_cast<int>(p.at(0)), p.at(1), R0_or_default(p, 2));
  if (name == "Comb_GenET_GenKT_Axes") return std::make_unique<fjc::Comb_GenET_GenKT_Axes>(static_cast<int>(p.at(0)), p.at(1), p.at(2), R0_or_default(p, 3));
  // clang-format on
  throw std::invalid_argument("unknown N-subjettiness axes definition: " +
                              name);
}

fjc::DefaultMeasureType to_default_measure_type(const std::string &name) {
  if (name == "pt_R")
    return fjc::pt_R;
  if (name == "E_theta")
    return fjc::E_theta;
  if (name == "lorentz_dot")
    return fjc::lorentz_dot;
  if (name == "perp_lorentz_dot")
    return fjc::perp_lorentz_dot;
  throw std::invalid_argument("unknown N-subjettiness measure_type: " + name);
}

std::unique_ptr<fjc::MeasureDefinition>
make_measure(const std::string &name, const params_t &p,
             const std::string &measure_type) {
  const auto type = to_default_measure_type(measure_type);
  // clang-format off
  if (name == "NormalizedMeasure") return std::make_unique<fjc::NormalizedMeasure>(p.at(0), p.at(1), type);
  if (name == "UnnormalizedMeasure") return std::make_unique<fjc::UnnormalizedMeasure>(p.at(0), type);
  if (name == "NormalizedCutoffMeasure") return std::make_unique<fjc::NormalizedCutoffMeasure>(p.at(0), p.at(1), p.at(2), type);
  if (name == "UnnormalizedCutoffMeasure") return std::make_unique<fjc::UnnormalizedCutoffMeasure>(p.at(0), p.at(1), type);
  if (name == "ConicalMeasure") return std::make_unique<fjc::ConicalMeasure>(p.at(0), p.at(1));
  if (name == "OriginalGeometricMeasure") return std::make_unique<fjc::OriginalGeometricMeasure>(p.at(0));
  if (name == "ModifiedGeometricMeasure") return std::make_unique<fjc::ModifiedGeometricMeasure>(p.at(0));
  if (name == "ConicalGeometricMeasure") return std::make_unique<fjc::ConicalGeometricMeasure>(p.at(0), p.at(1), p.at(2));
  if (name == "XConeMeasure") return std::make_unique<fjc::XConeMeasure>(p.at(0), p.at(1));
  // clang-format on
  throw std::invalid_argument("unknown N-subjettiness measure definition: " +
                              name);
}

// tau_N for every jet, or tau_N / tau_M when M > 0.
py::array_t<double>
nsubjettiness(const array_d &px, const array_d &py, const array_d &pz,
              const array_d &E, const array_i64 &offsets, int N, int M,
              const std::string &axes, const params_t &axes_params,
              const std::string &measure, const params_t &measure_params,
              const std::string &measure_type) {
  const JetBatch jets(px, py, pz, E, offsets);
  std::unique_ptr<fj::FunctionOfPseudoJet<double>> fn;
  rethrow_fastjet_errors([&] {
    const auto axes_def = make_axes(axes, axes_params);
    const auto measure_def =
        make_measure(measure, measure_params, measure_type);
    if (M > 0) {
      fn = std::make_unique<fjc::NsubjettinessRatio>(N, M, *axes_def,
                                                     *measure_def);
    } else {
      fn = std::make_unique<fjc::Nsubjettiness>(N, *axes_def, *measure_def);
    }
  });
  return apply_function(*fn, jets);
}

// ---------------------------------------------------------------------------
// Energy correlation functions

fjc::EnergyCorrelator::Measure to_ecf_measure(const std::string &name) {
  if (name == "pt_R")
    return fjc::EnergyCorrelator::pt_R;
  if (name == "E_theta")
    return fjc::EnergyCorrelator::E_theta;
  if (name == "E_inv")
    return fjc::EnergyCorrelator::E_inv;
  throw std::invalid_argument("unknown energy correlator measure: " + name);
}

fjc::EnergyCorrelator::Strategy to_ecf_strategy(const std::string &name) {
  if (name == "storage_array")
    return fjc::EnergyCorrelator::storage_array;
  if (name == "slow")
    return fjc::EnergyCorrelator::slow;
  throw std::invalid_argument("unknown energy correlator strategy: " + name);
}

std::unique_ptr<fj::FunctionOfPseudoJet<double>>
make_energy_correlator(const std::string &name, const params_t &p,
                       const std::string &measure,
                       const std::string &strategy) {
  const auto m = to_ecf_measure(measure);
  const auto s = to_ecf_strategy(strategy);
  auto u = [&](std::size_t i) { return static_cast<unsigned int>(p.at(i)); };
  // clang-format off
  if (name == "EnergyCorrelator") return std::make_unique<fjc::EnergyCorrelator>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorRatio") return std::make_unique<fjc::EnergyCorrelatorRatio>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorDoubleRatio") return std::make_unique<fjc::EnergyCorrelatorDoubleRatio>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorC1") return std::make_unique<fjc::EnergyCorrelatorC1>(p.at(0), m, s);
  if (name == "EnergyCorrelatorC2") return std::make_unique<fjc::EnergyCorrelatorC2>(p.at(0), m, s);
  if (name == "EnergyCorrelatorD2") return std::make_unique<fjc::EnergyCorrelatorD2>(p.at(0), m, s);
  if (name == "EnergyCorrelatorGeneralized") return std::make_unique<fjc::EnergyCorrelatorGeneralized>(static_cast<int>(p.at(0)), u(1), p.at(2), m, s);
  if (name == "EnergyCorrelatorGeneralizedD2") return std::make_unique<fjc::EnergyCorrelatorGeneralizedD2>(p.at(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorNseries") return std::make_unique<fjc::EnergyCorrelatorNseries>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorN2") return std::make_unique<fjc::EnergyCorrelatorN2>(p.at(0), m, s);
  if (name == "EnergyCorrelatorN3") return std::make_unique<fjc::EnergyCorrelatorN3>(p.at(0), m, s);
  if (name == "EnergyCorrelatorMseries") return std::make_unique<fjc::EnergyCorrelatorMseries>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorM2") return std::make_unique<fjc::EnergyCorrelatorM2>(p.at(0), m, s);
  if (name == "EnergyCorrelatorCseries") return std::make_unique<fjc::EnergyCorrelatorCseries>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorUseries") return std::make_unique<fjc::EnergyCorrelatorUseries>(u(0), p.at(1), m, s);
  if (name == "EnergyCorrelatorU1") return std::make_unique<fjc::EnergyCorrelatorU1>(p.at(0), m, s);
  if (name == "EnergyCorrelatorU2") return std::make_unique<fjc::EnergyCorrelatorU2>(p.at(0), m, s);
  if (name == "EnergyCorrelatorU3") return std::make_unique<fjc::EnergyCorrelatorU3>(p.at(0), m, s);
  // clang-format on
  throw std::invalid_argument("unknown energy correlator: " + name);
}

py::array_t<double>
energy_correlator(const array_d &px, const array_d &py, const array_d &pz,
                  const array_d &E, const array_i64 &offsets,
                  const std::string &name, const params_t &params,
                  const std::string &measure, const std::string &strategy) {
  const JetBatch jets(px, py, pz, E, offsets);
  std::unique_ptr<fj::FunctionOfPseudoJet<double>> fn;
  rethrow_fastjet_errors(
      [&] { fn = make_energy_correlator(name, params, measure, strategy); });
  return apply_function(*fn, jets);
}

// ---------------------------------------------------------------------------
// SoftDrop

fjc::RecursiveSymmetryCutBase::SymmetryMeasure
to_symmetry_measure(const std::string &name) {
  using Base = fjc::RecursiveSymmetryCutBase;
  if (name == "scalar_z")
    return Base::scalar_z;
  if (name == "vector_z")
    return Base::vector_z;
  if (name == "y")
    return Base::y;
  if (name == "theta_E")
    return Base::theta_E;
  if (name == "cos_theta_E")
    return Base::cos_theta_E;
  throw std::invalid_argument("unknown SoftDrop symmetry_measure: " + name);
}

fjc::RecursiveSymmetryCutBase::RecursionChoice
to_recursion_choice(const std::string &name) {
  using Base = fjc::RecursiveSymmetryCutBase;
  if (name == "larger_pt")
    return Base::larger_pt;
  if (name == "larger_mt")
    return Base::larger_mt;
  if (name == "larger_m")
    return Base::larger_m;
  if (name == "larger_E")
    return Base::larger_E;
  throw std::invalid_argument("unknown SoftDrop recursion_choice: " + name);
}

// The structure SoftDrop attaches to its result, or nullptr.  This compares
// type names instead of using dynamic_cast (has_structure_of): the structure
// is created inside the fastjet-contrib library, and on macOS a dynamic_cast
// from this module does not match its type_info.
const fjc::RecursiveSymmetryCutBase::StructureType *
softdrop_structure(const fj::PseudoJet &jet) {
  using Structure = fjc::RecursiveSymmetryCutBase::StructureType;
  const fj::PseudoJetStructureBase *s = jet.structure_ptr();
  if (s == nullptr ||
      std::strcmp(typeid(*s).name(), typeid(Structure).name()) != 0) {
    return nullptr;
  }
  return static_cast<const Structure *>(s);
}

// Grooms every jet.  Returns per-jet arrays (px, py, pz, E, delta_R,
// symmetry, mu, n_constituents) and the flat, per-jet sorted positions of
// the constituents that survive grooming.
py::tuple softdrop(const array_d &px, const array_d &py, const array_d &pz,
                   const array_d &E, const array_i64 &offsets, double beta,
                   double symmetry_cut, const std::string &symmetry_measure,
                   double R0, double mu_cut,
                   const std::string &recursion_choice) {
  const JetBatch jets(px, py, pz, E, offsets);
  const auto measure = to_symmetry_measure(symmetry_measure);
  const fjc::SoftDrop sd(beta, symmetry_cut, measure, R0, mu_cut,
                         to_recursion_choice(recursion_choice));
  // SoftDrop needs a jet with a clustering history, and fastjet's Recluster
  // cannot rebuild one from a jet made of bare constituents.  So cluster each
  // jet here with the definition SoftDrop would recluster with (C/A, or the
  // e+e- equivalent for the energy-based symmetry measures), which makes its
  // own reclustering a no-op.
  const bool ee = measure == fjc::RecursiveSymmetryCutBase::theta_E ||
                  measure == fjc::RecursiveSymmetryCutBase::cos_theta_E;
  const fj::JetDefinition jet_def =
      ee ? fj::JetDefinition(fj::ee_genkt_algorithm,
                             fj::JetDefinition::max_allowable_R, 0.0)
         : fj::JetDefinition(fj::cambridge_algorithm,
                             fj::JetDefinition::max_allowable_R);

  const auto n = jets.size();
  py::array_t<double> out_px(n), out_py(n), out_pz(n), out_E(n);
  py::array_t<double> out_delta_R(n), out_symmetry(n), out_mu(n);
  py::array_t<std::int64_t> out_counts(n);
  std::vector<std::int64_t> kept;
  {
    double *gpx = out_px.mutable_data(), *gpy = out_py.mutable_data();
    double *gpz = out_pz.mutable_data(), *gE = out_E.mutable_data();
    double *dR = out_delta_R.mutable_data();
    double *sym = out_symmetry.mutable_data(), *mu = out_mu.mutable_data();
    std::int64_t *counts = out_counts.mutable_data();

    py::gil_scoped_release release;
    rethrow_fastjet_errors([&] {
      std::vector<fj::PseudoJet> constituents;
      for (py::ssize_t j = 0; j < n; ++j) {
        jets.constituents(j, constituents);
        gpx[j] = gpy[j] = gpz[j] = gE[j] = 0.0;
        dR[j] = sym[j] = mu[j] = nan;
        counts[j] = 0;
        if (constituents.empty()) {
          continue;
        }
        // the groomed jet refers to `cs`: read it before `cs` goes away
        const fj::ClusterSequence cs(constituents, jet_def);
        const fj::PseudoJet groomed = sd(cs.exclusive_jets(1).front());
        gpx[j] = groomed.px();
        gpy[j] = groomed.py();
        gpz[j] = groomed.pz();
        gE[j] = groomed.E();
        if (const auto *s = softdrop_structure(groomed)) {
          dR[j] = s->delta_R();
          sym[j] = s->symmetry();
          mu[j] = s->mu();
        }
        if (groomed.has_constituents()) {
          const std::size_t first = kept.size();
          for (const auto &c : groomed.constituents()) {
            kept.push_back(c.user_index());
          }
          std::sort(kept.begin() + static_cast<std::ptrdiff_t>(first),
                    kept.end());
          counts[j] = static_cast<std::int64_t>(kept.size() - first);
        }
      }
    });
  }
  py::array_t<std::int64_t> out_kept(kept.size());
  std::copy(kept.begin(), kept.end(), out_kept.mutable_data());
  return py::make_tuple(out_px, out_py, out_pz, out_E, out_delta_R,
                        out_symmetry, out_mu, out_counts, out_kept);
}

} // namespace

void register_contrib(py::module_ &m) {
  m.def("contrib_nsubjettiness", &nsubjettiness, "px"_a, "py"_a, "pz"_a, "E"_a,
        "offsets"_a, "N"_a, "M"_a, "axes"_a, "axes_params"_a, "measure"_a,
        "measure_params"_a, "measure_type"_a,
        "N-subjettiness tau_N (or tau_N/tau_M for M > 0) of each jet; "
        "backs fastjet.contrib.Nsubjettiness.");
  m.def("contrib_energy_correlator", &energy_correlator, "px"_a, "py"_a, "pz"_a,
        "E"_a, "offsets"_a, "name"_a, "params"_a, "measure"_a, "strategy"_a,
        "An energy correlation function of each jet; backs "
        "fastjet.contrib.EnergyCorrelator*.");
  m.def("contrib_softdrop", &softdrop, "px"_a, "py"_a, "pz"_a, "E"_a,
        "offsets"_a, "beta"_a, "symmetry_cut"_a, "symmetry_measure"_a, "R0"_a,
        "mu_cut"_a, "recursion_choice"_a,
        "SoftDrop-groomed four-momentum, structure and kept constituents "
        "of each jet; backs fastjet.contrib.SoftDrop.");
}
