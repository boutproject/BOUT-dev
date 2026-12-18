#include <cstdio>

#include "bout/array.hxx"
#include "bout/boutexception.hxx"
#include "bout/fft.hxx"
#include "bout/globalindexer.hxx"
#include "bout/output.hxx"
#include "gtest/gtest.h"
// Note: petsclib included after globalindexer, or MPI_Waitall
// in mpi_wrapper.hxx is expanded as a macro
#include "bout/hyprelib.hxx"
#include "bout/petsclib.hxx"

GTEST_API_ int main(int argc, char** argv) {

  // Make sure fft functions are both quiet and deterministic by
  // setting fft_measure to false
  bout::fft::fft_init(false);

  // Initialise MPI even when a filtered test never requests a communicator.
  // BoutComm::cleanup() below always finalises it.
  BoutComm::setArgs(argc, argv);
  BoutComm::get();

  printf("Running main() from bout_test_main.cxx\n");
  testing::InitGoogleTest(&argc, argv);

  // We throw and catch a bunch of exceptions as part of running the tests, and
  // the backtrace generation can _significantly_ slow them down
  BoutException::disableBacktrace();

  // Explicitly setup and teardown PETSc to avoid reentry problems
  // with certain MPI implementations (see #1916 for details)
  output.disable();
  PetscLib petsclib{};
  bout::HypreLib hyprelib{};
  output.enable();

  int result = RUN_ALL_TESTS();

  // Explicit cleanup of PetscLib because it might get destroyed
  // _after_ `output`
  output.disable();
  bout::HypreLib::cleanup();
  PetscLib::cleanup();
  output.enable();

  // Clean up the array store, so valgrind doesn't report false
  // positives
  Array<double>::cleanup();
  Array<int>::cleanup();
  Array<bool>::cleanup();
  // Match BoutFinalise: parser distance calculations also cache this type.
  Array<unsigned long>::cleanup();

  // MPI communicator, including MPI_Finalize()
  BoutComm::cleanup();
  return result;
}
