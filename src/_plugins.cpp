// BSD 3-Clause License; see
// https://github.com/scikit-hep/fastjet/blob/main/LICENSE

// The jet algorithms that FastJet and fastjet-contrib provide as plugins.
//
// FastJet's SWIG interface does not wrap them. Each function here builds one
// and puts it in a SWIG-wrapped JetDefinition, which then owns it, as do the
// C++ copies that every ClusterSequence makes of its JetDefinition. The Python
// classes in fastjet._plugins call these with validated arguments.

#include <list>
#include <map>
#include <memory>
#include <string>
#include <vector>

// Same visibility as in _ext.cpp (see the comment there).
#if defined(__GNUC__)
#pragma GCC visibility push(default)
#endif
#include <fastjet/ATLASConePlugin.hh>
#include <fastjet/CDFJetCluPlugin.hh>
#include <fastjet/CDFMidPointPlugin.hh>
#include <fastjet/CMSIterativeConePlugin.hh>
#include <fastjet/D0RunIConePlugin.hh>
#include <fastjet/D0RunIIConePlugin.hh>
#include <fastjet/D0RunIpre96ConePlugin.hh>
#include <fastjet/EECambridgePlugin.hh>
#include <fastjet/GridJetPlugin.hh>
#include <fastjet/JadePlugin.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/NestedDefsPlugin.hh>
#include <fastjet/SISConePlugin.hh>
#include <fastjet/SISConeSphericalPlugin.hh>
#include <fastjet/TrackJetPlugin.hh>
#include <fastjet/contrib/ValenciaPlugin.hh>
#if defined(__GNUC__)
#pragma GCC visibility pop
#endif

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "_swig.hpp"

namespace fj = fastjet;
namespace py = pybind11;

namespace {

// SISCone's cache is a set of static variables that hold on to the particles of
// the last event. If its ClusterSequence deletes itself, as with
// JetDefinition's call operator, the next run with caching reads freed memory
// (FastJet 3.6.0).
constexpr bool no_caching = false;

void set_plugin(py::object jetdef,
                std::unique_ptr<fj::JetDefinition::Plugin> plugin) {
  fj::JetDefinition definition(plugin.release());
  definition.delete_plugin_when_unused();
  *swigtocpp<fj::JetDefinition *>(jetdef) = definition;
}

// Define a function that takes a JetDefinition and Plugin's constructor
// arguments.
template <typename Plugin, typename... Args>
void def_plugin(py::module_ &m, const char *name) {
  m.def(name, [](py::object jetdef, Args... args) {
    set_plugin(jetdef, std::make_unique<Plugin>(args...));
  });
}

// The SplitMergeScale of this name, for the plugins for hadron collisions.
template <typename Plugin>
typename Plugin::SplitMergeScale hadron_scale(const std::string &name) {
  static const std::map<std::string, typename Plugin::SplitMergeScale> scales =
      {{"SM_pt", Plugin::SM_pt},
       {"SM_Et", Plugin::SM_Et},
       {"SM_mt", Plugin::SM_mt},
       {"SM_pttilde", Plugin::SM_pttilde}};
  return scales.at(name);
}

} // namespace

void register_plugins(py::module_ &m) {
  auto plugins = m.def_submodule(
      "plugins", "Set the plugin of a JetDefinition; backs fastjet._plugins.");

  // SWIG does not wrap the copy constructor of JetDefinition.
  plugins.def("copy_definition", [](py::object to, py::object from) {
    *swigtocpp<fj::JetDefinition *>(to) = *swigtocpp<fj::JetDefinition *>(from);
  });

  def_plugin<fj::ATLASConePlugin, double, double, double>(plugins,
                                                          "ATLASConePlugin");
  def_plugin<fj::CMSIterativeConePlugin, double, double>(
      plugins, "CMSIterativeConePlugin");
  def_plugin<fj::D0RunIConePlugin, double, double, double>(plugins,
                                                           "D0RunIConePlugin");
  def_plugin<fj::D0RunIpre96ConePlugin, double, double, double>(
      plugins, "D0RunIpre96ConePlugin");
  def_plugin<fj::D0RunIIConePlugin, double, double, double>(
      plugins, "D0RunIIConePlugin");
  def_plugin<fj::EECambridgePlugin, double>(plugins, "EECambridgePlugin");

  // The Python classes order the arguments of the two CDF plugins like C++'s
  // compact constructors, followed by those that only the full ones take.
  plugins.def("CDFJetCluPlugin", [](py::object jetdef, double cone_radius,
                                    double overlap_threshold,
                                    double seed_threshold, int iratch,
                                    int adjacency_cut, int max_iterations) {
    set_plugin(jetdef, std::make_unique<fj::CDFJetCluPlugin>(
                           seed_threshold, cone_radius, adjacency_cut,
                           max_iterations, iratch, overlap_threshold));
  });
  plugins.def(
      "CDFMidPointPlugin",
      [](py::object jetdef, double cone_radius, double overlap_threshold,
         double seed_threshold, double cone_area_fraction, int max_pair_size,
         int max_iterations, const std::string &split_merge_scale) {
        using Plugin = fj::CDFMidPointPlugin;
        set_plugin(jetdef, std::make_unique<Plugin>(
                               seed_threshold, cone_radius, cone_area_fraction,
                               max_pair_size, max_iterations, overlap_threshold,
                               hadron_scale<Plugin>(split_merge_scale)));
      });

  plugins.def("GridJetPlugin", [](py::object jetdef, double ymax,
                                  double requested_grid_spacing,
                                  py::object post) {
    const auto post_jet_def = post.is_none()
                                  ? fj::JetDefinition()
                                  : *swigtocpp<fj::JetDefinition *>(post);
    set_plugin(jetdef, std::make_unique<fj::GridJetPlugin>(
                           ymax, requested_grid_spacing, post_jet_def));
  });

  plugins.def("JadePlugin", [](py::object jetdef, const std::string &strategy) {
    using Plugin = fj::JadePlugin;
    static const std::map<std::string, Plugin::Strategy> strategies = {
        {"strategy_NNH", Plugin::strategy_NNH},
        {"strategy_NNFJN2Plain", Plugin::strategy_NNFJN2Plain}};
    set_plugin(jetdef, std::make_unique<Plugin>(strategies.at(strategy)));
  });

  plugins.def("NestedDefsPlugin", [](py::object jetdef,
                                     const std::vector<py::object> &defs) {
    std::list<fj::JetDefinition> definitions;
    for (const auto &def : defs) {
      definitions.push_back(*swigtocpp<fj::JetDefinition *>(def));
    }
    set_plugin(jetdef, std::make_unique<fj::NestedDefsPlugin>(definitions));
  });

  plugins.def("SISConePlugin", [](py::object jetdef, double cone_radius,
                                  double overlap_threshold, int n_pass_max,
                                  double protojet_ptmin,
                                  const std::string &split_merge_scale,
                                  double split_merge_stopping_scale) {
    using Plugin = fj::SISConePlugin;
    set_plugin(jetdef,
               std::make_unique<Plugin>(cone_radius, overlap_threshold,
                                        n_pass_max, protojet_ptmin, no_caching,
                                        hadron_scale<Plugin>(split_merge_scale),
                                        split_merge_stopping_scale));
  });
  plugins.def("SISConeSphericalPlugin", [](py::object jetdef,
                                           double cone_radius,
                                           double overlap_threshold,
                                           int n_pass_max, double protojet_Emin,
                                           const std::string &split_merge_scale,
                                           double split_merge_stopping_scale) {
    using Plugin = fj::SISConeSphericalPlugin;
    static const std::map<std::string, Plugin::SplitMergeScale> scales = {
        {"SM_E", Plugin::SM_E}, {"SM_Etilde", Plugin::SM_Etilde}};
    set_plugin(jetdef,
               std::make_unique<Plugin>(cone_radius, overlap_threshold,
                                        n_pass_max, protojet_Emin, no_caching,
                                        scales.at(split_merge_scale),
                                        split_merge_stopping_scale));
  });

  plugins.def("TrackJetPlugin", [](py::object jetdef, double radius,
                                   int jet_scheme, int track_scheme) {
    set_plugin(jetdef,
               std::make_unique<fj::TrackJetPlugin>(
                   radius, static_cast<fj::RecombinationScheme>(jet_scheme),
                   static_cast<fj::RecombinationScheme>(track_scheme)));
  });

  m.def(
      "recombiner_description",
      [](py::object jetdef) {
        return swigtocpp<fj::JetDefinition *>(jetdef)
            ->recombiner()
            ->description();
      },
      "The description of the recombiner of a JetDefinition.");

  plugins.def("ValenciaPlugin", [](py::object jetdef, double R, double beta,
                                   py::object gamma) {
    set_plugin(jetdef,
               std::make_unique<fj::contrib::ValenciaPlugin>(
                   R, beta, gamma.is_none() ? beta : gamma.cast<double>()));
  });

  // The condition under which ClusterSequence's exclusive-jet methods do not
  // warn.
  m.def(
      "exclusive_jets_meaningful",
      [](py::object jetdef) {
        const auto &definition = *swigtocpp<fj::JetDefinition *>(jetdef);
        switch (definition.jet_algorithm()) {
        case fj::kt_algorithm:
        case fj::cambridge_algorithm:
        case fj::ee_kt_algorithm:
          return true;
        case fj::genkt_algorithm:
        case fj::ee_genkt_algorithm:
          return definition.extra_param() >= 0;
        case fj::plugin_algorithm:
          return definition.plugin()->exclusive_sequence_meaningful();
        default:
          return false;
        }
      },
      "Whether exclusive jets are well defined for a JetDefinition.");
}
