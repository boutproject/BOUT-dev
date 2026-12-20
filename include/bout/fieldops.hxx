#pragma once
#ifndef BOUT_FIELDOPS_HXX
#define BOUT_FIELDOPS_HXX

#include "bout/array.hxx"
#include "bout/assert.hxx"
#include "bout/bout_types.hxx"
#include "bout/build_config.hxx"
#include "bout/build_defines.hxx"
#include "bout/region.hxx"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <type_traits>

#if BOUT_HAS_CUDA
#include <cuda_runtime.h>
#elif BOUT_HAS_HIP
#include <hip/hip_runtime.h>
#endif

class Mesh;
class Field3D;
class Field3DParallel;
class Field2D;
class FieldPerp;

namespace bout::detail {
// This is defined in field3d.cxx
// It is used because Mesh is an incomplete type so methods cannot be called
// in the template functions in this header file.
const Region<Ind3D>& getField3DRegion(const Mesh* mesh, std::optional<size_t> regionID);
size_t getField3DRegionID(const Mesh* mesh, const std::string& region_name);
std::optional<size_t> meshGetCommonRegionID(Mesh* mesh, std::optional<size_t> regionID1,
                                            std::optional<size_t> regionID2);
} // namespace bout::detail

template <typename T>
struct is_expr_field2d : std::false_type {};

template <>
struct is_expr_field2d<Field2D> : std::true_type {};

template <typename T>
inline constexpr bool is_expr_field2d_v = is_expr_field2d<std::decay_t<T>>::value;

// Base template: nothing is an expression by default
template <typename T>
struct is_expr_field3d : std::false_type {};

template <>
struct is_expr_field3d<Field3D> : std::true_type {};

template <>
struct is_expr_field3d<Field3DParallel> : std::true_type {};

template <typename T>
struct is_expr_fieldperp : std::false_type {};

template <>
struct is_expr_fieldperp<FieldPerp> : std::true_type {};

template <typename T>
inline constexpr bool is_expr_fieldperp_v = is_expr_fieldperp<std::decay_t<T>>::value;

// Helper variable template
template <typename T>
inline constexpr bool is_expr_field3d_v = is_expr_field3d<std::decay_t<T>>::value;

template <typename T>
struct is_expr_constant : std::bool_constant<std::is_arithmetic_v<T>> {};

template <typename T>
inline constexpr bool is_expr_constant_v = is_expr_constant<std::decay_t<T>>::value;

template <typename T>
struct is_expr_constant<Constant<T>>
    : std::integral_constant<bool, is_expr_constant_v<std::decay_t<T>>> {};

constexpr int THREADS = 128;
namespace bout {
namespace op {
struct Assign {
  int scale = 1;
  int offset = 0;
  template <typename Expr>
  BOUT_HOST_DEVICE void operator()(int idx, BoutReal* out, const Expr& expr) const {
    out[(idx * scale) + offset] = expr.lhs(idx) + expr.rhs(idx);
  }
};

struct Add {
  template <typename LView, typename RView>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx, const LView& L,
                                                        const RView& R) const {
    return L(idx) + R(idx);
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(BoutReal a, BoutReal b) const {
    return a + b;
  }
};
struct Sub {
  template <typename LView, typename RView>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx, const LView& L,
                                                        const RView& R) const {
    return L(idx) - R(idx);
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(BoutReal a, BoutReal b) const {
    return a - b;
  }
};
struct Mul {
  template <typename LView, typename RView>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx, const LView& L,
                                                        const RView& R) const {
    return L(idx) * R(idx);
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(BoutReal a, BoutReal b) const {
    return a * b;
  }
};
struct Div {
  template <typename LView, typename RView>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx, const LView& L,
                                                        const RView& R) const {
    return L(idx) / R(idx);
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(BoutReal a, BoutReal b) const {
    return a / b;
  }
};
struct IfElse {
  bool condition;

  template <typename LView, typename RView>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx, const LView& L,
                                                        const RView& R) const {
    return condition ? L(idx) : R(idx);
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(BoutReal a, BoutReal b) const {
    return condition ? a : b;
  }
};
}; // namespace op

namespace reduce {

struct Min {
  struct State {
    BoutReal value;
  };

  BOUT_HOST_DEVICE static State identity() {
    return {std::numeric_limits<BoutReal>::infinity()};
  }
  BOUT_HOST_DEVICE static void accumulate(State& state, BoutReal value) {
    state.value = value < state.value ? value : state.value;
  }
  BOUT_HOST_DEVICE static void combine(State& state, const State& other) {
    state.value = other.value < state.value ? other.value : state.value;
  }
  static BoutReal finalize(const State& state) { return state.value; }
};

struct Max {
  struct State {
    BoutReal value;
  };

  BOUT_HOST_DEVICE static State identity() {
    return {-std::numeric_limits<BoutReal>::infinity()};
  }
  BOUT_HOST_DEVICE static void accumulate(State& state, BoutReal value) {
    state.value = value > state.value ? value : state.value;
  }
  BOUT_HOST_DEVICE static void combine(State& state, const State& other) {
    state.value = other.value > state.value ? other.value : state.value;
  }
  static BoutReal finalize(const State& state) { return state.value; }
};

struct Mean {
  struct State {
    BoutReal sum;
    int count;
  };

  BOUT_HOST_DEVICE static State identity() { return {0.0, 0}; }
  BOUT_HOST_DEVICE static void accumulate(State& state, BoutReal value) {
    state.sum += value;
    state.count += 1;
  }
  BOUT_HOST_DEVICE static void combine(State& state, const State& other) {
    state.sum += other.sum;
    state.count += other.count;
  }
  static BoutReal finalize(const State& state) {
    return state.sum / static_cast<BoutReal>(state.count);
  }
};

} // namespace reduce
}; // namespace bout

template <typename ExprView>
struct ReductionView {
  ExprView expr;
  const int* indices;
  int num_indices;

  BOUT_HOST_DEVICE BOUT_FORCEINLINE int size() const { return num_indices; }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal valueAtRegionPos(int idx) const {
    return expr(indices[idx]);
  }
};

template <typename ExprView>
ReductionView<ExprView> makeReductionView(const ExprView& expr,
                                          const Array<int>& indices) {
  return ReductionView<ExprView>{expr, indices.size() > 0 ? &indices[0] : nullptr,
                                 indices.size()};
}

#if (BOUT_HAS_CUDA && defined(__CUDACC__)) || (BOUT_HAS_HIP && defined(__HIPCC__))
template <typename Expr>
__global__ void __launch_bounds__(THREADS) evaluatorExpr(BoutReal* out, const Expr expr) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  int e = expr.size();

  // Out-of-bounds version
  if (tid >= e) {
    return;
  }
  int idx = expr.regionIdx(tid);
  out[idx] = expr(idx); // single‐pass fusion

  // Grid-strided loop
  //int stride = blockDim.x * gridDim.x;
  //for (int i = tid; i < e; i += stride) {
  //  int idx = expr.regionIdx(i);
  //  out[idx] = expr(idx); // single‐pass fusion
  //}
}

template <typename Reducer, typename ExprView>
__global__ void __launch_bounds__(THREADS)
    reducerExpr(typename Reducer::State* partials, const ExprView expr) {
  using State = typename Reducer::State;

  __shared__ State shared[THREADS];

  const int tid = threadIdx.x;
  const int global = blockIdx.x * blockDim.x + tid;
  const int stride = blockDim.x * gridDim.x;

  State local = Reducer::identity();

  for (int i = global; i < expr.size(); i += stride) {
    Reducer::accumulate(local, expr.valueAtRegionPos(i));
  }

  shared[tid] = local;
  __syncthreads();

  for (int offset = blockDim.x / 2; offset > 0; offset /= 2) {
    if (tid < offset) {
      Reducer::combine(shared[tid], shared[tid + offset]);
    }
    __syncthreads();
  }

  if (tid == 0) {
    partials[blockIdx.x] = shared[0];
  }
}
#endif

#if (BOUT_HAS_CUDA && defined(__CUDACC__)) || (BOUT_HAS_HIP && defined(__HIPCC__))
struct StreamsRAII {
#if BOUT_HAS_HIP
  using Stream = hipStream_t;
  static auto create(Stream* stream) { return hipStreamCreate(stream); }
  static auto destroy(Stream stream) { return hipStreamDestroy(stream); }
  static void synchronize(Stream stream) {
    auto error = hipStreamSynchronize(stream);
    if (error != hipSuccess) {
      throw BoutException("HIP stream synchronization failed: {}",
                          hipGetErrorString(error));
    }
  }
  static constexpr auto success = hipSuccess;
#else
  using Stream = cudaStream_t;
  static auto create(Stream* stream) { return cudaStreamCreate(stream); }
  static auto destroy(Stream stream) { return cudaStreamDestroy(stream); }
  [[nodiscard]] static auto synchronize(Stream stream) {
    return cudaStreamSynchronize(stream);
  }
  /// Keep the CUDA diagnostic and the expression operation together.
  static void check(cudaError_t error, const char* operation, const char* stage) {
    if (error != cudaSuccess) {
      throw BoutException("CUDA error {} {}: {}", stage, operation,
                          cudaGetErrorString(error));
    }
  }
  static constexpr auto success = cudaSuccess;
#endif
  std::vector<Stream> streams;

  Stream get() {
    Stream stream = 0;

    if (streams.empty()) {
      if (const auto error = create(&stream); error != success) {
#if BOUT_HAS_CUDA
        // The next operation should not report this same creation error again.
        static_cast<void>(cudaGetLastError());
        throw BoutException("Failed to create CUDA stream: {}",
                            cudaGetErrorString(error));
#else
        throw BoutException("Failed to create GPU stream");
#endif
      }
    } else {
      stream = streams.back();
      streams.pop_back();
    }

    return stream;
  }

  void put(Stream stream) { streams.push_back(stream); }

  /// Only return a stream to the pool after its kernel completes successfully.
  template <typename Launch>
  void run(const char* operation, Launch launch) {
#if BOUT_HAS_CUDA
    // Do not attribute an outstanding error to the kernel we are about to launch.
    check(cudaGetLastError(), operation, "before");
#endif
    auto stream = get();
    try {
      launch(stream);
#if BOUT_HAS_HIP
      synchronize(stream);
#else
      const auto launch_error = cudaGetLastError();
      // A prior asynchronous error can surface at launch. Wait before releasing
      // the caller's buffers even if the launch reported an error.
      const auto wait_error = synchronize(stream);
      check(launch_error, operation, "launching");
      check(wait_error, operation, "synchronizing");
#endif
      put(stream);
    } catch (...) {
      // Destruction can itself report a device error. Preserve the first one.
      static_cast<void>(destroy(stream));
      throw;
    }
  }

  ~StreamsRAII() {
    for (auto& stream : streams) {
      static_cast<void>(destroy(stream));
    }
  }

  StreamsRAII() = default;
  StreamsRAII(const StreamsRAII&) = delete;
  StreamsRAII(StreamsRAII&&) = delete;
  StreamsRAII& operator=(const StreamsRAII&) = delete;
  StreamsRAII& operator=(StreamsRAII&&) = delete;
};
inline struct StreamsRAII streams;
#endif

template <typename Reducer, typename ExprView>
auto reduceExpr(const ExprView& expr_view) -> typename Reducer::State {
  using State = typename Reducer::State;

  ASSERT1(expr_view.size() > 0);

#if (BOUT_HAS_CUDA && defined(__CUDACC__)) || (BOUT_HAS_HIP && defined(__HIPCC__))
  if (expr_view.size() == 0) {
    // Match the CPU loop in builds without the non-empty assertion.
    return Reducer::identity();
  }
  int blocks = 1 + (expr_view.size() - 1) / THREADS;
  blocks = blocks < 1024 ? blocks : 1024;
  Array<State> partials(blocks);

  streams.run("reduceExpr", [&](auto stream) {
    reducerExpr<Reducer><<<blocks, THREADS, 0, stream>>>(&partials[0], expr_view);
  });

  State result = Reducer::identity();
  for (int i = 0; i < blocks; ++i) {
    Reducer::combine(result, partials[i]);
  }
  return result;
#else
  State result = Reducer::identity();
  for (int i = 0; i < expr_view.size(); ++i) {
    Reducer::accumulate(result, expr_view.valueAtRegionPos(i));
  }
  return result;
#endif
}

template <typename ResT, typename L, typename R, typename Func>
struct BinaryExpr {
  typename L::View lhs;
  typename R::View rhs;
  Array<int> indices;
  Func f;

  Mesh* mesh;
  CELL_LOC location = CELL_CENTRE;
  DirectionTypes directions;
  std::optional<size_t> regionID;
  std::optional<int> yindex;

  template <typename IndType>
  BinaryExpr(const typename L::View& lhs, const typename R::View& rhs, Func f, Mesh* mesh,
             CELL_LOC location, DirectionTypes directions, std::optional<size_t> regionID,
             const Region<IndType>& region, std::optional<int> yindex = std::nullopt)
      : lhs(lhs), rhs(rhs), indices(region.getLinearIndices()), f(f), mesh(mesh),
        location(location), directions(directions), regionID(regionID), yindex(yindex) {}

  BinaryExpr(const typename L::View& lhs, const typename R::View& rhs, Func f, Mesh* mesh,
             CELL_LOC location, DirectionTypes directions, std::optional<size_t> regionID,
             const Array<int>& indices, std::optional<int> yindex = std::nullopt)
      : lhs(lhs), rhs(rhs), indices(indices), f(f), mesh(mesh), location(location),
        directions(directions), regionID(regionID), yindex(yindex) {}

  BinaryExpr& operator=(const BinaryExpr&) = delete;
  BinaryExpr& operator=(BinaryExpr&&) = delete;

  BOUT_FORCEINLINE int size() const { return indices.size(); }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx) const {
    return f(idx, lhs, rhs); // single‐pass fusion
  }
  template <typename IndType>
  BOUT_HOST_DEVICE BOUT_FORCEINLINE auto operator[](const IndType& d) const
      -> decltype(d.ind, BoutReal{}) {
    if constexpr (std::is_same_v<ResT, Field2D>) {
      return operator()(d.ind / d.nz);
    } else {
      return operator()(d.ind);
    }
  }
  BOUT_HOST_DEVICE BOUT_FORCEINLINE int regionIdx(int idx) const { return indices[idx]; }

  bool hasParallelSlices() const {
    if constexpr (is_expr_constant_v<L> && is_expr_constant_v<R>) {
      return false;
    } else if constexpr (is_expr_constant_v<L>) {
      return rhs.hasParallelSlices();
    } else if constexpr (is_expr_constant_v<R>) {
      return lhs.hasParallelSlices();
    } else {
      return lhs.hasParallelSlices() && rhs.hasParallelSlices();
    }
  }
  int numberParallelSlices() const {
    if (!hasParallelSlices()) {
      return 0;
    }
    if constexpr (is_expr_constant_v<L> && is_expr_constant_v<R>) {
      return 0;
    } else if constexpr (is_expr_constant_v<L>) {
      return rhs.numberParallelSlices();
    } else if constexpr (is_expr_constant_v<R>) {
      return lhs.numberParallelSlices();
    } else {
      ASSERT2(lhs.numberParallelSlices() == rhs.numberParallelSlices());
      return lhs.numberParallelSlices();
    }
  }
  auto yup(int slice = 0) const {
    return BinaryExpr<ResT, L, R, Func>{
        lhs.yup(slice),
        rhs.yup(slice),
        f,
        mesh,
        location,
        directions,
        bout::detail::meshGetCommonRegionID(mesh, lhs.yup(slice).getRegionID(),
                                            rhs.yup(slice).getRegionID()),
        indices,
        yindex};
  }
  auto ydown(int slice = 0) const {
    return BinaryExpr<ResT, L, R, Func>{
        lhs.ydown(slice),
        rhs.ydown(slice),
        f,
        mesh,
        location,
        directions,
        bout::detail::meshGetCommonRegionID(mesh, lhs.ydown(slice).getRegionID(),
                                            rhs.ydown(slice).getRegionID()),
        indices,
        yindex};
  }

  struct View {
    typename L::View lhs;
    typename R::View rhs;
    const int* indices;
    int num_indices;
    Func f;
    std::optional<size_t> regionID;
    int mul = 1;
    int div = 1;

    View& setScale(int mul, int div) {
      this->mul = mul;
      this->div = div;
      return *this;
    }
    BOUT_FORCEINLINE bool hasParallelSlices() const {
      if constexpr (is_expr_constant_v<L> && is_expr_constant_v<R>) {
        return false;
      } else if constexpr (is_expr_constant_v<L>) {
        return rhs.hasParallelSlices();
      } else if constexpr (is_expr_constant_v<R>) {
        return lhs.hasParallelSlices();
      } else {
        return lhs.hasParallelSlices() && rhs.hasParallelSlices();
      }
    }
    BOUT_FORCEINLINE int numberParallelSlices() const {
      if (!hasParallelSlices()) {
        return 0;
      }
      if constexpr (is_expr_constant_v<L> && is_expr_constant_v<R>) {
        return 0;
      } else if constexpr (is_expr_constant_v<L>) {
        return rhs.numberParallelSlices();
      } else if constexpr (is_expr_constant_v<R>) {
        return lhs.numberParallelSlices();
      } else {
        ASSERT2(lhs.numberParallelSlices() == rhs.numberParallelSlices());
        return lhs.numberParallelSlices();
      }
    }
    BOUT_HOST_DEVICE BOUT_FORCEINLINE auto yup(int slice = 0) const {
      auto result = *this;
      result.lhs = lhs.yup(slice);
      result.rhs = rhs.yup(slice);
      return result;
    }
    BOUT_HOST_DEVICE BOUT_FORCEINLINE auto ydown(int slice = 0) const {
      auto result = *this;
      result.lhs = lhs.ydown(slice);
      result.rhs = rhs.ydown(slice);
      return result;
    }
    BOUT_HOST_DEVICE BOUT_FORCEINLINE int size() const { return num_indices; }
    BOUT_HOST_DEVICE BOUT_FORCEINLINE int regionIdx(int idx) const {
      return indices[idx];
    }
    BOUT_HOST_DEVICE BOUT_FORCEINLINE BoutReal operator()(int idx) const {
      return f((idx * mul) / div, lhs, rhs); // single‐pass fusion
    }

    std::optional<size_t> getRegionID() const { return regionID; }
  };

  operator View() { return View{lhs, rhs, indices.begin(), indices.size(), f, regionID}; }
  operator View() const {
    return View{lhs, rhs, indices.begin(), indices.size(), f, regionID};
  }

  void evaluate(BoutReal* data) const {
#if (BOUT_HAS_CUDA && defined(__CUDACC__)) || (BOUT_HAS_HIP && defined(__HIPCC__))
    if (size() == 0) {
      return;
    }
    const int blocks = 1 + (size() - 1) / THREADS;
    streams.run("BinaryExpr::evaluate", [&](auto stream) {
      evaluatorExpr<<<blocks, THREADS, 0, stream>>>(data, static_cast<View>(*this));
    });
#else
    if constexpr (std::is_same_v<ResT, Field3D>) {
      // Optimize common case of Field3D on CPUs.
      // Get the Region without directly using incomplete Mesh type
      const auto& region = bout::detail::getField3DRegion(mesh, regionID);
      for (auto block = region.getBlocks().cbegin(), end = region.getBlocks().cend();
           block < end; ++block) {
        const int block_begin = block->first.ind;
        const int block_end = block->second.ind;

        // Help optimizer establish loop bounds
        BOUT_ASSUME(block_begin >= 0);
        BOUT_ASSUME(block_begin <= block_end);

        for (int idx = block_begin; idx < block_end; ++idx) {
          data[idx] = operator()(idx);
        }
      }
    } else {
      int e = size();
      for (int i = 0; i < e; ++i) {
        int idx = regionIdx(i);
        data[idx] = operator()(idx); // single‐pass fusion
      }
    }
#endif
  }

  Mesh* getMesh() const { return mesh; }
  CELL_LOC getLocation() const { return location; }
  DirectionTypes getDirections() const { return directions; }
  std::optional<size_t> getRegionID() const { return regionID; };
  int getIndex() const { return yindex.value_or(-1); }
};

#endif // BOUT_FIELDSOPS_HXX
