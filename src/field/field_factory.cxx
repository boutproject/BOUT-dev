/**************************************************************************
 * Copyright 2010 - 2026 BOUT++ contributors
 *
 * Contact: Ben Dudson, dudson2@llnl.gov
 *
 * This file is part of BOUT++.
 *
 * BOUT++ is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * BOUT++ is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with BOUT++.  If not, see <http://www.gnu.org/licenses/>.
 *
 **************************************************************************/

#include <bout/field_factory.hxx>

#include <bout/bout_enum_class.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/fieldperp.hxx>
#include <bout/globals.hxx>
#include <bout/output.hxx>
#include <bout/sys/expressionparser.hxx>
#include <bout/traits.hxx>
#include <bout/utils.hxx>

#include "fieldgenerators.hxx"
#include "fmt/format.h"

#include <cmath>
#include <memory>
#include <string>

using bout::generator::Context;

/// Helper function to create a FieldValue generator from a BoutReal
FieldGeneratorPtr generator(BoutReal value) {
  return std::make_shared<FieldValue>(value);
}

/// Helper function to create a FieldValuePtr from a pointer to BoutReal
FieldGeneratorPtr generator(BoutReal* ptr) {
  return std::make_shared<FieldValuePtr>(ptr);
}

BOUT_ENUM_CLASS(GridVariableFunction, field3d, field2d, boutreal);

namespace {
/// Provides a placeholder whose target can be changed after creation.
/// This enables recursive FieldGenerator expressions to be generated
class FieldIndirect : public FieldGenerator {
public:
  /// depth_limit sets the maximum iteration depth. Set to < 0 for no limit
  FieldIndirect(std::string name, int depth_limit = 0)
      : name(name), depth_limit(depth_limit) {}

  /// Set the target, to be called when generator is called
  void setTarget(FieldGeneratorPtr fieldgen) { target = fieldgen; }

  double generate(const Context& ctx) override {
    if (depth_counter == depth_limit) {
      throw BoutException("Calling {:s} to recursion depth {:d} exceeds maximum {:d}\n",
                          name, depth_counter, depth_limit);
    }
    ++depth_counter;
    BoutReal result = target->generate(ctx);
    --depth_counter;
    return result;
  }

  /// Note: returns the name rather than target->str, to avoid infinite recursion
  std::string str() const override { return name; }

private:
  std::string name; ///< Name of the expression being pointed to
  int depth_counter{
      0}; ///< Counts the iteration depth, to provide a maximum number of iterations
  int depth_limit{
      0}; ///< Maximum call depth. If 0 then no recursion allowed (generate fails first time).

  FieldGeneratorPtr target;
};

// Read variables from the grid file and make them available in expressions
template<IsField T>
auto add_grid_variable(FieldFactory& factory, Mesh& mesh, const std::string& name) {
  factory.addGenerator(fmt::format("gridvar:{}", name),
                       std::make_shared<GridVariable<T>>(&mesh, name));
}

auto read_grid_variables(FieldFactory& factory, Mesh* mesh, Options& options) {
  auto& field_variables = options["input"]["grid_variables"].doc(
      "Variables to read from the grid file and make available in expressions");

  if (field_variables.cbegin() == field_variables.cend()) {
    return;
  }

  if (mesh == nullptr) {
    throw BoutException("A mesh is required for `input:grid_variables`");
  }

  for (const auto& [name, value] : field_variables) {
    if (not mesh->isDataSourceGridFile()) {
      throw BoutException(
          "A grid file ('mesh:file') is required for `input:grid_variables`");
    }

    if (not mesh->sourceHasVar(name)) {
      const auto filename = Options::root()["mesh"]["file"].as<std::string>();
      throw BoutException(
          "Grid file '{}' missing `{}` specified in `input:grid_variables`", filename,
          name);
    }

    const auto func = value.as<GridVariableFunction>();
    switch (func) {
    case GridVariableFunction::field3d:
      add_grid_variable<Field3D>(factory, *mesh, name);
      break;
    case GridVariableFunction::field2d:
      add_grid_variable<Field2D>(factory, *mesh, name);
      break;
    case GridVariableFunction::boutreal:
      BoutReal var{};
      mesh->get(var, name);
      factory.addGenerator(name, std::make_shared<FieldValue>(var));
      break;
    }
  }
}
} // namespace

//////////////////////////////////////////////////////////
// FieldFactory public functions

FieldFactory::FieldFactory(Mesh* localmesh, Options* opt)
    : fieldmesh(localmesh == nullptr ? bout::globals::mesh : localmesh),
      options(opt == nullptr ? Options::getRoot() : opt) {

  // Set options
  // Note: don't use 'options' here because 'options' is a 'const Options*'
  // pointer, so this would fail if the "input" section is not present.
  Options& nonconst_options{opt == nullptr ? Options::root() : *opt};

  // Convert from string, or FieldFactory is used to parse the string
  auto str =
      nonconst_options["input"]["transform_from_field_aligned"].withDefault<std::string>(
          "true");
  if ((str == "true") or (str == "True")) {
    transform_from_field_aligned = true;
  } else if ((str == "false") or (str == "False")) {
    transform_from_field_aligned = false;
  } else {
    throw ParseException(
        "Invalid boolean given as input:transform_from_field_aligned: '{:s}'",
        nonconst_options["input"]["transform_from_field_aligned"].as<std::string>());
  }

  // Convert using stoi rather than Options, or a FieldFactory is used to parse
  // the string, leading to infinite loop.
  try {
    max_recursion_depth =
        std::stoi(nonconst_options["input"]["max_recursion_depth"]
                      .doc("Maximum recursion depth allowed in expressions. 0 = no "
                           "recursion; -1 = unlimited")
                      .withDefault<std::string>("0"));
  } catch (const std::exception&) {
    throw ParseException(
        "Invalid integer given as input:max_recursion_depth: '{:s}'",
        nonconst_options["input"]["max_recursion_depth"].as<std::string>());
  }

  // Useful values
  addGenerator("pi", std::make_shared<FieldValue>(PI));
  addGenerator("π", std::make_shared<FieldValue>(PI));

  // Boolean values
  addGenerator("true", std::make_shared<FieldValue>(1));
  addGenerator("false", std::make_shared<FieldValue>(0));

  // Python converts booleans to True/False
  addGenerator("True", std::make_shared<FieldValue>(1));
  addGenerator("False", std::make_shared<FieldValue>(0));

  // Some standard functions
  addGenerator("sin", std::make_shared<FieldGenOneArg<sin>>(nullptr, "sin"));
  addGenerator("cos", std::make_shared<FieldGenOneArg<cos>>(nullptr, "cos"));
  addGenerator("tan", std::make_shared<FieldGenOneArg<tan>>(nullptr, "tan"));

  addGenerator("acos", std::make_shared<FieldGenOneArg<acos>>(nullptr, "acos"));
  addGenerator("asin", std::make_shared<FieldGenOneArg<asin>>(nullptr, "asin"));
  addGenerator("atan", std::make_shared<FieldATan>(nullptr));

  addGenerator("sinh", std::make_shared<FieldGenOneArg<sinh>>(nullptr, "sinh"));
  addGenerator("cosh", std::make_shared<FieldGenOneArg<cosh>>(nullptr, "cosh"));
  addGenerator("tanh", std::make_shared<FieldGenOneArg<tanh>>(nullptr, "tanh"));

  addGenerator("exp", std::make_shared<FieldGenOneArg<exp>>(nullptr, "exp"));
  addGenerator("log", std::make_shared<FieldGenOneArg<log>>(nullptr, "log"));
  addGenerator("gauss", std::make_shared<FieldGaussian>(nullptr, nullptr));
  addGenerator("abs", std::make_shared<FieldGenOneArg<fabs>>(nullptr, "abs"));
  addGenerator("sqrt", std::make_shared<FieldGenOneArg<sqrt>>(nullptr, "sqrt"));
  addGenerator("H", std::make_shared<FieldHeaviside>(nullptr));
  addGenerator("erf", std::make_shared<FieldGenOneArg<erf>>(nullptr, "erf"));
  addGenerator("fmod", std::make_shared<FieldGenTwoArg<fmod>>(nullptr, nullptr));

  addGenerator("min", std::make_shared<FieldMin>());
  addGenerator("max", std::make_shared<FieldMax>());
  addGenerator("clamp", std::make_shared<FieldClamp>());

  addGenerator("power", std::make_shared<FieldGenTwoArg<pow>>(nullptr, nullptr));

  addGenerator("round", std::make_shared<FieldRound>(nullptr));
  addGenerator("unit_integral", std::make_shared<FieldUnitIntegral>());

  // Ballooning transform
  addGenerator("ballooning", std::make_shared<FieldBallooning>(fieldmesh));

  // Mixmode function
  addGenerator("mixmode", std::make_shared<FieldMixmode>());

  // TanhHat function
  addGenerator("tanhhat",
               std::make_shared<FieldTanhHat>(nullptr, nullptr, nullptr, nullptr));

  // Where switch function
  addGenerator("where", std::make_shared<FieldWhere>(nullptr, nullptr, nullptr));

  // Periodic in the Y direction?
  addGenerator("is_periodic_y", std::make_shared<FieldPeriodicY>());

  // Variables from the grid file
  read_grid_variables(*this, fieldmesh, nonconst_options);
}

Field2D FieldFactory::create2D(const std::string& value, const Options* opt,
                               Mesh* localmesh, CELL_LOC loc, BoutReal t) const {
  return create2D(parse(value, opt), localmesh, loc, t);
}

Field2D FieldFactory::create2D(FieldGeneratorPtr gen, Mesh* localmesh, CELL_LOC loc,
                               BoutReal t) const {

  if (localmesh == nullptr) {
    if (fieldmesh == nullptr) {
      throw BoutException("FieldFactory not created with mesh and no mesh passed in");
    }
    localmesh = fieldmesh;
  }

  if (!gen) {
    throw BoutException("Couldn't create 2D field from null generator");
  }

  Field2D result{localmesh};

  result.allocate();
  result.setLocation(loc);

  BOUT_FOR(i, result.getRegion("RGN_ALL")) {
    result[i] = gen->generate(Context(i, loc, localmesh, t));
  };

  return result;
}

Field3D FieldFactory::create3D(const std::string& value, const Options* opt,
                               Mesh* localmesh, CELL_LOC loc, BoutReal t) const {
  return create3D(parse(value, opt), localmesh, loc, t);
}

Field3D FieldFactory::create3D(FieldGeneratorPtr gen, Mesh* localmesh, CELL_LOC loc,
                               BoutReal t) const {

  if (localmesh == nullptr) {
    if (fieldmesh == nullptr) {
      throw BoutException("FieldFactory not created with mesh and no mesh passed in");
    }
    localmesh = fieldmesh;
  }

  if (!gen) {
    throw BoutException("Couldn't create 3D field from null generator");
  }

  const auto y_direction =
      transform_from_field_aligned ? YDirectionType::Aligned : YDirectionType::Standard;

  auto result = Field3D(localmesh).setLocation(loc).setDirectionY(y_direction).allocate();

  BOUT_FOR(i, result.getRegion("RGN_ALL")) {
    result[i] = gen->generate(Context(i, loc, localmesh, t));
  };

  if (transform_from_field_aligned) {
    if (auto coords = result.getCoordinates(); coords == nullptr) {
      // Should not lead to issues. If called from the coordinates
      // constructor, then this is expected, and the result will be
      // transformed. Otherwise, if the field is used untransformed,
      // the inconsistency will be detected.
      output_warn.write("Skipping parallel transformation - coordinates not set!\n");
    } else {
      if (coords->getParallelTransform().canToFromFieldAligned()) {
        // Transform from field aligned coordinates, to be compatible with
        // older BOUT++ inputs. This is not a particularly "nice" solution.
        result = fromFieldAligned(result, "RGN_ALL");
      } else {
        result.setDirectionY(YDirectionType::Standard);
      }
    }
  }

  return result;
}

FieldPerp FieldFactory::createPerp(const std::string& value, const Options* opt,
                                   Mesh* localmesh, CELL_LOC loc, BoutReal t) const {
  return createPerp(parse(value, opt), localmesh, loc, t);
}

FieldPerp FieldFactory::createPerp(FieldGeneratorPtr gen, Mesh* localmesh, CELL_LOC loc,
                                   BoutReal t) const {

  if (localmesh == nullptr) {
    if (fieldmesh == nullptr) {
      throw BoutException("FieldFactory not created with mesh and no mesh passed in");
    }
    localmesh = fieldmesh;
  }

  if (!gen) {
    throw BoutException("Couldn't create FieldPerp from null generator");
  }

  const auto y_direction =
      transform_from_field_aligned ? YDirectionType::Aligned : YDirectionType::Standard;

  auto result =
      FieldPerp(localmesh).setLocation(loc).setDirectionY(y_direction).allocate();

  BOUT_FOR(i, result.getRegion("RGN_ALL")) {
    result[i] = gen->generate(Context(i, loc, localmesh, t));
  };

  if (transform_from_field_aligned) {
    if (auto coords = result.getCoordinates(); coords == nullptr) {
      // Should not lead to issues. If called from the coordinates
      // constructor, then this is expected, and the result will be
      // transformed. Otherwise, if the field is used untransformed,
      // the inconsistency will be detected.
      output_warn.write("Skipping parallel transformation - coordinates not set!\n");
    } else {
      if (coords->getParallelTransform().canToFromFieldAligned()) {
        // Transform from field aligned coordinates, to be compatible with
        // older BOUT++ inputs. This is not a particularly "nice" solution.
        result = fromFieldAligned(result, "RGN_ALL");
      }
    }
  }

  return result;
}

const Options* FieldFactory::findOption(const Options* opt, const std::string& name,
                                        std::string& val) const {
  const Options* result = opt;

  // Check if name contains a section separator ':'
  if (auto pos = name.find(':'); pos == std::string::npos) {
    // No separator. Try this section, and then go through parents

    while (!result->isSet(name)) {
      result = result->getParent();
      if (result == nullptr) {
        throw ParseException("Cannot find variable '{:s}'", name);
      }
    }
    result->get(name, val, "");

  } else {
    // Go to the root, and go up through sections
    result = Options::getRoot();

    size_t lastpos = 0;
    while (pos != std::string::npos) {
      std::string sectionname = name.substr(lastpos, pos);
      if (sectionname.length() > 0) {
        result = result->getSection(sectionname);
      }
      lastpos = pos + 1;
      pos = name.find(':', lastpos);
    }
    // Now look for the name in this section

    std::string varname = name.substr(lastpos);

    if (!result->isSet(varname)) {
      // Not in this section
      throw ParseException("Cannot find variable '{:s}'", name);
    }

    result->get(varname, val, "");
  }

  return result;
}

FieldGeneratorPtr FieldFactory::resolve(const std::string& name) const {
  if (options != nullptr) {
    // Check if in cache
    std::string key;
    if (name.find(':') != std::string::npos) {
      // Already has section
      key = name;
    } else {
      key = options->str();
      if (key.length() > 0) {
        key += ":";
      }
      key += name;
    }

    auto cached_value = cache.find(key);
    if (cached_value != cache.end()) {
      // Found in cache
      return cached_value->second;
    }

    // Look up in options

    // Check if already looking up this symbol
    for (const auto& lookup_value : lookup) {
      if (key == lookup_value) {
        // Name matches, so already looking up
        output_error << "ExpressionParser lookup stack:\n";
        for (const auto& stack_value : lookup) {
          output_error << stack_value << " -> ";
        }
        output_error << name << endl;
        throw BoutException("ExpressionParser: Infinite recursion in parsing '{:s}'",
                            name);
      }
    }

    // Find the option, including traversing sections.
    // Throws exception if not found
    std::string value;
    const Options* section = findOption(options, name, value);

    if (max_recursion_depth != 0) {
      // Recursion allowed. If < 0 then no limit, if > 0 then recursion limited

      // Create an object which can be used in FieldGenerator trees.
      // The target does not yet exist, but will be set after parsing is complete
      auto indirection = std::make_shared<FieldIndirect>(name, max_recursion_depth);

      cache[key] = indirection;
      FieldGeneratorPtr g = parse(value, section);
      indirection->setTarget(
          g); // set so that calls to self will point to the right place
      cache[key] = g;
      return g;
    }
    // Recursion not allowed. Keep track of keys being resolved
    // This is done so that an error can be printed at parse time rather
    // than run time (generate call).

    lookup.push_back(key);

    FieldGeneratorPtr g = parse(value, section);

    cache[key] = g;

    lookup.pop_back();

    return g;
  }
  output << "ExpressionParser error: Can't find generator '" << name << "'" << endl;
  return nullptr;
}

std::multiset<ExpressionParser::FuzzyMatch>
FieldFactory::fuzzyFind(const std::string& name,
                        std::string::size_type max_distance) const {
  // First use parent fuzzyFind to check the list of generators
  auto matches = ExpressionParser::fuzzyFind(name, max_distance);

  if (options == nullptr) {
    return matches;
  }

  // Now we can also search the options for likely candidates too
  for (const auto& match : options->fuzzyFind(name, max_distance)) {
    matches.insert({match.match.str(), match.distance});
  }

  return matches;
}

FieldGeneratorPtr FieldFactory::parse(const std::string& input,
                                      const Options* opt) const {

  // Check if in the cache
  std::string key = "#" + input;
  if (opt != nullptr) {
    key = opt->str() + key; // Include options context in key
  }

  if (auto it = cache.find(key); it != cache.end()) {
    return it->second;
  }

  // Save the current options
  const Options* oldoptions = options;

  // Store the options tree for token lookups
  if (opt != nullptr) {
    options = opt;
  }

  FieldGeneratorPtr expr = parseString(input);

  cache[key] = expr;

  options = oldoptions;

  return expr;
}

FieldFactory* FieldFactory::get() {
  static FieldFactory instance(nullptr, Options::getRoot());

  return &instance;
}

void FieldFactory::cleanCache() { cache.clear(); }
