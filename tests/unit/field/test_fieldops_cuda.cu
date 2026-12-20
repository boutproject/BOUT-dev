#include "bout/field3d.hxx"

#include <cstdio>
#include <cstdlib>
#include <string_view>

#include <cuda_runtime.h>
#include <umpire/ResourceManager.hpp>

int main(int argc, char** argv) {
  if (argc != 2) {
    return EXIT_FAILURE;
  }
  const std::string_view mode = argv[1];
  const bool fault = mode == "evaluate" or mode == "reduce";

  // Create the allocator before the Array caches that depend on it.
  umpire::ResourceManager::getInstance();
  auto input = Array<BoutReal>::fromValues({1., 3.});
  auto output = Array<BoutReal>::fromValues({-1., -1.});
  const auto indices = mode == "empty" ? Array<int>(0) : Array<int>::fromValues({0, 1});
  using Expr = BinaryExpr<Field3D, Field3D, Field3D, bout::op::Add>;
  const Expr expr{Field3D::View{fault ? nullptr : input.begin()},
                  Field3D::View{input.begin()},
                  {},
                  nullptr,
                  CELL_CENTRE,
                  {},
                  std::nullopt,
                  indices};
  const auto reduce = [&]() {
    return reduceExpr<bout::reduce::Min>(
               makeReductionView(static_cast<Expr::View>(expr), indices))
        .value;
  };

  const bool pending = mode == "pending" or mode == "pending_reduce";
  if (mode == "launch" or pending) {
    // A zero-block launch is rejected immediately and leaves the context usable.
    const auto invalid_launch = [&](cudaStream_t stream) {
      evaluatorExpr<<<0, THREADS, 0, stream>>>(output.begin(),
                                               static_cast<Expr::View>(expr));
    };
    if (pending) {
      invalid_launch(nullptr);
    }
    try {
      if (mode == "launch") {
        streams.run("test kernel", invalid_launch);
      } else if (mode == "pending_reduce") {
        reduce();
      } else {
        expr.evaluate(output.begin());
      }
      std::fprintf(stderr, "Missed %s error\n", argv[1]);
      return EXIT_FAILURE;
    } catch (const BoutException& error) {
      std::fprintf(stderr, "%s\n", error.what());
      const std::string_view message = error.what();
      const auto stage = mode == "launch"           ? "launching test kernel"
                         : mode == "pending_reduce" ? "before reduceExpr"
                                                    : "before BinaryExpr::evaluate";
      if (message.find(stage) == std::string_view::npos
          or message.find(cudaGetErrorString(cudaErrorInvalidConfiguration))
                 == std::string_view::npos
          or not streams.streams.empty() or output[0] != -1.) {
        return EXIT_FAILURE;
      }
    }
    // Fall through to check a subsequent valid evaluation and reduction.
  }

  if (fault) {
    // Exercise the path that borrows a previously successful stream.
    auto stream = streams.get();
    if (streams.synchronize(stream) != cudaSuccess) {
      return EXIT_FAILURE;
    }
    streams.put(stream);
    // Each bad load poisons its CUDA context. Check the exception in this
    // process, then bypass any allocator teardown that would call CUDA again.
    try {
      if (mode == "evaluate") {
        expr.evaluate(output.begin());
      } else {
        reduce();
      }
    } catch (const BoutException& error) {
      std::fprintf(stderr, "%s\n", error.what());
      const std::string_view message = error.what();
      const auto operation = mode == "evaluate" ? "BinaryExpr::evaluate" : "reduceExpr";
      if (message.find(operation) != std::string_view::npos
          and message.find("CUDA") != std::string_view::npos
          and message.find(cudaGetErrorString(cudaErrorIllegalAddress))
                  != std::string_view::npos
          and streams.streams.empty()) {
        std::_Exit(EXIT_SUCCESS);
      }
      std::_Exit(EXIT_FAILURE);
    }
    std::fprintf(stderr, "Faulty %s returned without throwing\n", argv[1]);
    std::_Exit(EXIT_FAILURE);
  }

  expr.evaluate(output.begin());
  const auto error = cudaGetLastError();
  if (error != cudaSuccess) {
    std::fprintf(stderr, "Unexpected CUDA error: %s\n", cudaGetErrorString(error));
    return EXIT_FAILURE;
  }
  if (mode == "empty") {
#if CHECK >= 1
    try {
      reduce();
      std::fprintf(stderr, "Accepted an empty reduction in a checked build\n");
      return EXIT_FAILURE;
    } catch (const BoutException& error) {
      if (std::string_view(error.what()).find("expr_view.size() > 0")
          == std::string_view::npos) {
        std::fprintf(stderr, "Unexpected exception: %s\n", error.what());
        return EXIT_FAILURE;
      }
    }
#else
    if (reduce() != bout::reduce::Min::identity().value) {
      return EXIT_FAILURE;
    }
#endif
    return (output[0] == -1. and output[1] == -1. and streams.streams.empty())
               ? EXIT_SUCCESS
               : EXIT_FAILURE;
  }
  if (mode != "valid" and mode != "launch" and not pending) {
    return EXIT_FAILURE;
  }
  const auto minimum = reduce();
  if (output[0] != 2. or output[1] != 6. or minimum != 2.
      or streams.streams.size() != 1) {
    std::fprintf(stderr, "Got [%g, %g], min %g and %zu pooled streams\n", output[0],
                 output[1], minimum, streams.streams.size());
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
