/*!
 * \file fieldgenerators.hxx
 *
 * These classes are used by FieldFactory
 */

#ifndef BOUT_FIELDGENERATORS_H
#define BOUT_FIELDGENERATORS_H

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/field.hxx>
#include <bout/field_factory.hxx>
#include <bout/sys/expressionparser.hxx>
#include <bout/sys/generator_context.hxx>
#include <bout/traits.hxx>
#include <bout/unused.hxx>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <utility>

//////////////////////////////////////////////////////////
// Generators from values

/// Creates a Field Generator using a pointer to value
/// WARNING: The value pointed to must remain in scope until this generator is finished
class FieldValuePtr : public FieldGenerator {
public:
  FieldValuePtr(BoutReal* val) : ptr(val) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> UNUSED(args)) override {
    return std::make_shared<FieldValuePtr>(ptr);
  }
  BoutReal generate(const bout::generator::Context&) override { return *ptr; }

private:
  BoutReal* ptr;
};

//////////////////////////////////////////////////////////
// Functions

/// Template class to define generators around a C function
using single_arg_op = BoutReal (*)(BoutReal);
template <single_arg_op Op>
class FieldGenOneArg : public FieldGenerator { ///< Template for single-argument function
public:
  FieldGenOneArg(FieldGeneratorPtr g, const std::string& name = "function")
      : gen(std::move(g)), name(name) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() != 1) {
      throw ParseException("Incorrect number of arguments to {:s}. Expecting 1, got {:d}",
                           name, args.size());
    }
    return std::make_shared<FieldGenOneArg<Op>>(args.front(), name);
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    return Op(gen->generate(pos));
  }
  std::string str() const override {
    return name + std::string("(") + gen->str() + std::string(")");
  }

private:
  FieldGeneratorPtr gen;
  std::string name; ///< A string describing the function, to be printed in error messages
};

/// Template for a FieldGenerator with two input arguments
using double_arg_op = BoutReal (*)(BoutReal, BoutReal);
template <double_arg_op Op>
class FieldGenTwoArg : public FieldGenerator { ///< Template for two-argument function
public:
  FieldGenTwoArg(FieldGeneratorPtr a, FieldGeneratorPtr b,
                 const std::string& name = "function")
      : A(std::move(a)), B(std::move(b)), name(name) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() != 2) {
      throw ParseException("Incorrect number of arguments to {:s}. Expecting 2, got {:d}",
                           name, args.size());
    }
    return std::make_shared<FieldGenTwoArg<Op>>(args.front(), args.back(), name);
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    return Op(A->generate(pos), B->generate(pos));
  }
  std::string str() const override {
    return name + std::string("(") + A->str() + "," + B->str() + std::string(")");
  }

private:
  FieldGeneratorPtr A, B;
  std::string name; ///< The name of the function, to be printed in error messages
};

/// Arc (Inverse) tangent. Either one or two argument versions
class FieldATan : public FieldGenerator {
public:
  FieldATan(FieldGeneratorPtr a, FieldGeneratorPtr b = nullptr)
      : A(std::move(a)), B(std::move(b)) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() == 1) {
      return std::make_shared<FieldATan>(args.front());
    }
    if (args.size() == 2) {
      return std::make_shared<FieldATan>(args.front(), args.back());
    }
    throw ParseException(
        "Incorrect number of arguments to atan function. Expecting 1 or 2, got {:d}",
        args.size());
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    if (B == nullptr) {
      return atan(A->generate(pos));
    }
    return atan2(A->generate(pos), B->generate(pos));
  }

private:
  FieldGeneratorPtr A, B;
};

/// Gaussian distribution, taking mean and width arguments
class FieldGaussian : public FieldGenerator {
public:
  FieldGaussian(FieldGeneratorPtr xin, FieldGeneratorPtr sin) : X(xin), s(sin) {}

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;

private:
  FieldGeneratorPtr X, s;
};

/// Heaviside function, switches between 0 and 1
class FieldHeaviside : public FieldGenerator {
public:
  FieldHeaviside(FieldGeneratorPtr g) : gen(g) {}

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;
  std::string str() const override {
    return std::string("H(") + gen->str() + std::string(")");
  }

private:
  FieldGeneratorPtr gen;
};

/// Minimum
class FieldMin : public FieldGenerator {
public:
  FieldMin() = default;
  FieldMin(const std::list<FieldGeneratorPtr> args) : input(args) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.empty()) {
      throw ParseException("min function must have some inputs");
    }
    return std::make_shared<FieldMin>(args);
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    auto it = input.begin();
    BoutReal result = (*it)->generate(pos);
    for (; it != input.end(); it++) {
      result = std::min(result, (*it)->generate(pos));
    }
    return result;
  }

private:
  std::list<FieldGeneratorPtr> input;
};

/// Maximum
class FieldMax : public FieldGenerator {
public:
  FieldMax() = default;
  FieldMax(const std::list<FieldGeneratorPtr> args) : input(args) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.empty()) {
      throw ParseException("max function must have some inputs");
    }
    return std::make_shared<FieldMax>(args);
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    auto it = input.begin();
    BoutReal result = (*it)->generate(pos);
    for (; it != input.end(); it++) {
      result = std::max(result, (*it)->generate(pos));
    }
    return result;
  }

private:
  std::list<FieldGeneratorPtr> input;
};

/// Clamp
///
/// Force a value to be in specified range
/// Also called `clip` e.g. in NumPy, but in C++17 std::clamp is in <algorithm>
///
/// Note that the result is not well defined if low > high
class FieldClamp : public FieldGenerator {
public:
  FieldClamp() = default;
  FieldClamp(FieldGeneratorPtr value, FieldGeneratorPtr low, FieldGeneratorPtr high)
      : value(std::move(value)), low(std::move(low)), high(std::move(high)) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() != 3) {
      throw ParseException(
          "clamp function must have three inputs (value, low, high) but got {:d}",
          args.size());
    }
    auto arg_it = std::begin(args);
    auto first = *arg_it++;
    auto second = *arg_it++;
    auto third = *arg_it;

    return std::make_shared<FieldClamp>(first, second, third);
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    BoutReal result = value->generate(pos);
    // Now ensure that result is between low and high values
    BoutReal lowval = low->generate(pos);
    if (result < lowval) {
      return lowval;
    }
    BoutReal highval = high->generate(pos);
    if (result > highval) {
      return highval;
    }
    return result;
  }

private:
  FieldGeneratorPtr value;     ///< The value to be clamped
  FieldGeneratorPtr low, high; ///< The range within which the result will be
};

/// Generator to round to the nearest integer
class FieldRound : public FieldGenerator {
public:
  FieldRound(FieldGeneratorPtr g) : gen(std::move(g)) {}

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() != 1) {
      throw ParseException("round function must have one input");
    }
    return std::make_shared<FieldRound>(args.front());
  }
  BoutReal generate(const bout::generator::Context& pos) override {
    BoutReal val = gen->generate(pos);
    if (val > 0.0) {
      return static_cast<int>(val + 0.5);
    }
    return static_cast<int>(val - 0.5);
  }

private:
  FieldGeneratorPtr gen;
};

/// Scale an expression so its volume integral over RGN_NOBNDRY is 1
class FieldUnitIntegral : public FieldGenerator {
public:
  explicit FieldUnitIntegral(FieldGeneratorPtr g = nullptr) : gen(std::move(g)) {}

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;
  std::string str() const override {
    return std::string("unit_integral(") + gen->str() + std::string(")");
  }

private:
  void populateCache(const bout::generator::Context& ctx);
  bool cacheMatches(const bout::generator::Context& ctx) const;

  FieldGeneratorPtr gen;
  Field3D cached_values{};
  Mesh* cached_mesh{nullptr};
  BoutReal cached_time{0.0};
  CELL_LOC cached_location{CELL_CENTRE};
  bool cache_valid{false};
  std::mutex cache_mutex;
};

//////////////////////////////////////////////////////////
// Ballooning transform
// Use a truncated Ballooning transform to enforce periodicity
// in doubly periodic domains

#include <bout/mesh.hxx>

class FieldBallooning : public FieldGenerator {
public:
  FieldBallooning(Mesh* m, FieldGeneratorPtr a = nullptr, int n = 3)
      : mesh(m), arg(a), ball_n(n) {}
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;

private:
  Mesh* mesh;
  FieldGeneratorPtr arg;
  int ball_n; // How many times around in each direction
};

//////////////////////////////////////////////////////////
// Mix of mode numbers
// This is similar to BOUT initialisation option 3

class FieldMixmode : public FieldGenerator {
public:
  FieldMixmode(FieldGeneratorPtr a = nullptr, BoutReal seed = 0.5);
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;

private:
  /// Generate a random number between 0 and 1 (exclusive)
  /// given an arbitrary seed value
  ///
  /// This PRNG has no memory, i.e. you need to call it
  /// with a different seed each time.
  BoutReal genRand(BoutReal seed);

  FieldGeneratorPtr arg;
  BoutReal phase[14];
};

//////////////////////////////////////////////////////////
// TanhHat
class FieldTanhHat : public FieldGenerator {
public:
  // Constructor
  FieldTanhHat(FieldGeneratorPtr xin, FieldGeneratorPtr widthin,
               FieldGeneratorPtr centerin, FieldGeneratorPtr steepnessin)
      : X(xin), width(widthin), center(centerin), steepness(steepnessin) {};
  // Clone containing the list of arguments
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override;
  BoutReal generate(const bout::generator::Context& pos) override;

private:
  // The (x,y,z,t) field
  FieldGeneratorPtr X;
  // Other input arguments to the FieldTanhHat
  FieldGeneratorPtr width, center, steepness;
};

class FieldWhere : public FieldGenerator {
public:
  FieldWhere(FieldGeneratorPtr test, FieldGeneratorPtr gt0, FieldGeneratorPtr lt0)
      : test(test), gt0(gt0), lt0(lt0) {};

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (args.size() != 3) {
      throw ParseException("where expects 3 arguments (test, gt0, lt0) but got {:d}",
                           args.size());
    }
    auto arg_it = std::begin(args);
    auto first = *arg_it++;
    auto second = *arg_it++;
    auto third = *arg_it;

    return std::make_shared<FieldWhere>(first, second, third);
  }
  double generate(const bout::generator::Context& pos) override {
    if (test->generate(pos) > 0.0) {
      return gt0->generate(pos);
    }
    return lt0->generate(pos);
  }

  std::string str() const override {
    return std::string("where(") + test->str() + std::string(",") + gt0->str()
           + std::string(",") + lt0->str() + std::string(")");
  }

private:
  FieldGeneratorPtr test, gt0, lt0;
};

/// Function that evaluates to 1 when Y is periodic (i.e. in the core), 0 otherwise
/// Note: Assumes symmetricGlobalX
class FieldPeriodicY : public FieldGenerator {
public:
  FieldPeriodicY() = default;
  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> UNUSED(args)) override {
    return std::make_shared<FieldPeriodicY>();
  }
  BoutReal generate(const bout::generator::Context& ctx) override {
    const Mesh* mesh = ctx.getMesh();
    const BoutReal local_inner_boundary =
        0.5 * (mesh->GlobalX(mesh->xstart - 1) + mesh->GlobalX(mesh->xstart));
    const BoutReal local_outer_boundary =
        0.5 * (mesh->GlobalX(mesh->xend + 1) + mesh->GlobalX(mesh->xend));
    const int local_index = mesh->xstart
                            + int(((ctx.x() - local_inner_boundary)
                                   / (local_outer_boundary - local_inner_boundary))
                                  * (mesh->xend - mesh->xstart + 1));
    if (mesh->periodicY(local_index)) {
      return 1.0;
    }
    return 0.0;
  }
};

/// A grid file variable that can be used in expressions
///
/// The variable is read from Mesh when first used and shared between
/// clones. This is to avoid circular dependencies in construction.
template <IsField T>
class GridVariable : public FieldGenerator {
private:
  struct LazyLoaded {
    LazyLoaded(Mesh* mesh, std::string name)
        : mesh(mesh), name(std::move(name)), var(mesh) {}

    const T& get() {
      if (!is_loaded.load(std::memory_order_acquire)) {
        std::lock_guard<std::mutex> guard(load_mutex);
        if (!is_loaded.load(std::memory_order_relaxed)) {
          // Read and convert the variable once, then share it between all clones.
          if (mesh->get(var, name) != 0) {
            throw BoutException("Couldn't read GridVariable '{}'", name);
          }
          is_loaded.store(true, std::memory_order_release);
        }
      }
      return var;
    }

    Mesh* mesh;
    std::string name;
    T var;
    std::atomic<bool> is_loaded{false};
    std::mutex load_mutex;
  };

  std::shared_ptr<LazyLoaded> variable;

public:
  GridVariable(Mesh* mesh, std::string name)
      : variable(std::make_shared<LazyLoaded>(mesh, std::move(name))) {}

  GridVariable(std::shared_ptr<LazyLoaded> variable) : variable(std::move(variable)) {}

  double generate(const bout::generator::Context& ctx) override {
    return variable->get()(ctx.ix(), ctx.jy(), ctx.kz());
  }

  FieldGeneratorPtr clone(const std::list<FieldGeneratorPtr> args) override {
    if (!args.empty()) {
      throw ParseException("Variable '{}' takes no arguments but got {:d}",
                           variable->name, args.size());
    }
    return std::make_shared<GridVariable>(variable);
  }

  std::string str() const override { return variable->name; }
};

#endif // BOUT_FIELDGENERATORS_H
