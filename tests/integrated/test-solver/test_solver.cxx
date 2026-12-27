#include "bout/constants.hxx"
#include "bout/petsclib.hxx"
#include "bout/physicsmodel.hxx"
#include "bout/slepclib.hxx"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

// A simple phyics model for integrating sin^2(t)
class TestSolver : public PhysicsModel {
public:
  Field3D field;

  int init(bool UNUSED(restarting)) override {
    solver->add(field, "field");
    return 0;
  }

  int rhs(BoutReal time) override {
    ddt(field) = sin(time) * sin(time);
    return 0;
  }
};

// An equation with the same solution, where the RHS function changes the field after using
// it, as some models do to set a floor. This must not have an effect on the solution.
// The equation depends on the field, so that implicit solvers need its derivative, which
// they calculate from differences between RHS evaluations.
class TestChangedField : public PhysicsModel {
public:
  Field3D field;
  // All solvers evaluate the RHS a last time with the solution at the final time
  BoutReal solution = 0.0;

  int init(bool UNUSED(restarting)) override {
    solver->add(field, "field");
    return 0;
  }

  int rhs(BoutReal time) override {
    solution = field(1, 1, 0);
    const BoutReal expected = (time / 2.) - (sin(2. * time) / 4.);
    ddt(field) = (sin(time) * sin(time)) - (10. * (field - expected));
    field = 0.0;
    return 0;
  }
};

int main(int argc, char** argv) {

  // The expected answer to the integral of \f$\int_0^{\pi/2}\sin^2(t)\f$
  constexpr BoutReal expected = PI / 4.;
  // Absolute tolerance for difference between the actual value and the
  // expected value
  constexpr BoutReal tolerance = 1.e-5;
  // For the second equation. Some solvers are less accurate there
  constexpr BoutReal tolerance_changed_field = 1.e-2;

  // Our own output to stdout, as main library will only be writing to log files
  Output output_test;

  // Currently hardcode solvers we don't want to test
  // Should be able to check which solvers aren't suitable
  std::vector<std::string> eigen_solvers = {"power", "slepc", "snes", "beuler"};

  for (auto& eigen_solver : eigen_solvers) {
    if (SolverFactory::getInstance().remove(eigen_solver)) {
      output_test << "Removed '" << eigen_solver << "' eigen solver\n";
    }
  }

  output_test << "\nTesting the following solvers:\n";
  for (auto& solver : SolverFactory::getInstance().listAvailable()) {
    output_test << "  " << solver << "\n";
  }
  // Explicit flush to make sure list of available solvers gets printed
  output_test << std::endl;

  auto& root = Options::root();

  root["mesh"]["MXG"] = 1;
  root["mesh"]["MYG"] = 1;
  root["mesh"]["nx"] = 3;
  root["mesh"]["ny"] = 1;
  root["mesh"]["nz"] = 1;

  root["output"]["enabled"] = false;
  root["restart_files"]["enabled"] = false;
  root["datadir"] = "data";

  // Set the command-line arguments
  SlepcLib::setArgs(argc, argv);
  PetscLib::setArgs(argc, argv);
  Solver::setArgs(argc, argv);
  BoutComm::setArgs(argc, argv);

  // Turn off writing to stdout for the main library
  Output::getInstance()->disable();

  bout::globals::mpi = new MpiWrapper();

  bout::globals::mesh = Mesh::create();
  bout::globals::mesh->load();

  constexpr BoutReal end = PI / 2.;
  constexpr int NOUT = 100;

  // Global options
  root["nout"] = NOUT;
  root["timestep"] = end / NOUT;

  // Don't error just because we haven't used all the options yet
  root["input"]["error_on_unused_options"] = false;

  // Solver-specific options
  root["euler"]["mxstep"] = 100000;
  root["euler"]["nout"] = NOUT;
  root["euler"]["timestep"] = end / (NOUT * 1000);

  root["rk4"]["adaptive"] = true;

  root["rkgeneric"]["adaptive"] = true;

  root["imexbdf2"]["adaptive"] = true;
  root["imexbdf2"]["adaptRtol"] = 1.e-5;

  root["petsc"]["rtol"] = 1e-7;

  root["snes"]["adaptive"] = true;

  root["splitrk"]["timestep"] = end / (NOUT * 500);
  root["splitrk"]["nstages"] = 3;
  root["splitrk"]["mxstep"] = 10000;
  root["splitrk"]["adaptive"] = false;

  // Solver and its actual value if it didn't pass
  std::map<std::string, BoutReal> errors;

  for (auto& name : SolverFactory::getInstance().listAvailable()) {

    output_test << "Testing " << name << " solver:";
    try {
      // Get specific options section for this solver. Can't just use default
      // "solver" section, as we run into problems when solvers use the same
      // name for an option with inconsistent defaults
      auto options = Options::getRoot()->getSection(name);
      auto solver = std::unique_ptr<Solver>{Solver::create(name, options)};

      TestSolver model{};
      solver->setModel(&model);

      BoutMonitor bout_monitor{};
      solver->addMonitor(&bout_monitor, Solver::BACK);

      solver->solve();

      auto solver_changed_field = std::unique_ptr<Solver>{Solver::create(name, options)};
      TestChangedField model_changed_field{};
      solver_changed_field->setModel(&model_changed_field);
      solver_changed_field->addMonitor(&bout_monitor, Solver::BACK);
      solver_changed_field->solve();

      if (std::abs(model.field(1, 1, 0) - expected) > tolerance) {
        output_test << " FAILED\n";
        errors[name] = model.field(1, 1, 0);
      } else if (std::abs(model_changed_field.solution - expected)
                 > tolerance_changed_field) {
        output_test << " FAILED if the RHS function changes the field\n";
        errors[name] = model_changed_field.solution;
      } else {
        output_test << " PASSED\n";
      }
    } catch (BoutException& e) {
      // Don't let one bad solver stop us trying the rest
      output_test << " ERROR\n";
      output_test << "Error encountered with solver " << name << "\n";
      output_test << e.what() << endl;
      errors[name] = 0.;
    }
  }

  if (!errors.empty()) {
    output_test << "\n => Some failed tests\n\n";
    for (auto& error : errors) {
      output_test << "    " << error.first << " got: " << error.second
                  << ", expected: " << expected << "\n";
    }
  } else {
    output_test << "\n => All tests passed\n";
  }

  return errors.size();
}
