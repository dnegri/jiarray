#pragma once

/**
 * @file JIArray.h
 * @brief High-performance multidimensional array container with flexible indexing
 *
 * This file contains the JIArray template class, a feature-rich N-dimensional array
 * implementation optimized for scientific computing and numerical analysis. It supports
 * both row-major and column-major storage orders, customizable indexing offsets,
 * array slicing, and vectorized operations.
 *
 * Key Features:
 * - Configurable storage order (row-major/column-major)
 * - Customizable index offsets (0-based or 1-based)
 * - Efficient slicing with view semantics
 * - Conditional SIMD vectorization
 * - STL-compatible iterators
 * - Compile-time type safety
 *
 * @author dnegri
 * @version 0.6
 * @date 2025-10-06
 */

#include "FastArray.h"
#include "JIArrayExpr.h"
#include "pch.h"
#include <algorithm>
#include <cassert>
#include <new>
#include <type_traits>
#include <vector>

#ifdef JIARRAY_CEREAL
    #include <cereal/archives/binary.hpp>
#endif

namespace dnegri::jiarray {

// ============================================================================
// Compile-time configuration for OpenMP usage
// ============================================================================
//
// JIARRAY_SIMD_LOOP / JIARRAY_SIMD_REDUCTION / JIARRAY_UNROLL are defined in
// pch.h with compiler-portable fallbacks (MSVC loop(ivdep), clang/GCC unroll
// pragmas, CUDA/ICC #pragma unroll).  To disable SIMD explicitly — e.g. when
// calling JIArray ops from inside an OpenMP parallel region — compile with
// -DJIARRAY_USE_SIMD=0 (or pre-define before including this header).
#ifdef JIARRAY_USE_SIMD
    #if JIARRAY_USE_SIMD == 0
        #undef  JIARRAY_SIMD_LOOP
        #undef  JIARRAY_SIMD_REDUCTION
        #define JIARRAY_SIMD_LOOP
        #define JIARRAY_SIMD_REDUCTION(op, var)
    #endif
#else
    #define JIARRAY_USE_SIMD 1
#endif

// ============================================================================
// Compile-time type traits and helpers
// ============================================================================

/**
 * @brief Type trait to detect JIArray types at compile time
 * @tparam T Type to check
 *
 * Base case: returns false_type for non-JIArray types.
 */
template <typename T>
struct is_jiarray : std::false_type {};

/// Forward declaration of JIArray template class
template <class T, size_t RANK = 1, class SEQ = std::make_index_sequence<RANK>>
class JIArray;

/**
 * @brief Specialization of is_jiarray for JIArray types
 * @tparam T Element type
 * @tparam RANK Array rank (dimensionality)
 * @tparam SEQ Index sequence
 */
template <class T, size_t RANK, class SEQ>
struct is_jiarray<JIArray<T, RANK, SEQ>> : std::true_type {};

/**
 * @brief Helper variable template for is_jiarray
 * @tparam T Type to check
 */
template <typename T>
inline constexpr bool is_jiarray_v = is_jiarray<T>::value;

/**
 * @brief Type trait to check if a type is integral or enum (valid for indexing)
 * @tparam T Type to check
 */
template <typename T>
struct is_index_type : std::disjunction<std::is_integral<T>, std::is_enum<T>> {};

/**
 * @brief Type trait to check if all types are integral or enum
 * @tparam Args Variadic types to check
 */
template <typename... Args>
struct all_integral : std::conjunction<is_index_type<Args>...> {};

/**
 * @brief Helper variable template for all_integral
 * @tparam Args Variadic types to check
 */
template <typename... Args>
inline constexpr bool all_integral_v = all_integral<Args...>::value;

/**
 * @brief size_t, one per element of an index pack: `index_size_t<INTS>...`
 *        declares one size_t parameter per dimension.
 *
 * Spelled as a dependent member type, not `index_size_t<INTS>...`: nvcc's
 * front end resolves the non-dependent decltype to size_t when it rewrites
 * a .cu file's host code for MSVC, which drops the pack (cl error C3543).
 * @tparam I The pack element (unused)
 */
template <size_t I>
struct index_size {
    using type = size_t;
};

/// @brief Helper alias for index_size
template <size_t I>
using index_size_t = typename index_size<I>::type;

/**
 * @brief Type trait to check if type is arithmetic (for scalar operations)
 * @tparam T Type to check
 */
template <typename T>
inline constexpr bool is_scalar_v = std::is_arithmetic_v<std::decay_t<T>>;

/**
 * @brief Compile-time index sequence validation helper
 * @tparam N Number of indices provided
 * @tparam RANK Expected array rank
 */
template <size_t N, size_t RANK>
struct validate_index_count {
    static_assert(N == RANK, "Number of indices must match array rank");
    static constexpr bool value = (N == RANK);
};

// ============================================================================
// Main JIArray class
// ============================================================================

/**
 * @class JIArray
 * @brief High-performance N-dimensional array container with flexible memory layout
 *
 * JIArray is a template class providing efficient multidimensional array operations
 * with the following features:
 * - Configurable storage order (row-major or column-major)
 * - Customizable index offsets (0-based or 1-based indexing)
 * - Efficient slicing operations with view semantics
 * - Conditional vectorized arithmetic operations
 * - STL-compatible iterators
 * - Compile-time type safety
 *
 * @tparam T Element type (must be default constructible)
 * @tparam RANK Array dimensionality (must be > 0)
 * @tparam INTS Parameter pack for index sequence
 *
 * @section example_usage Example Usage
 * @code
 * // Create a 3x4 matrix with 1-based indexing
 * zint2 matrix;
 * matrix.init(3, 4);
 *
 * // Access elements
 * matrix(1, 1) = 42;
 *
 * // Slice to get a row
 * zint1 row = matrix.slice(2);
 *
 * // Arithmetic operations
 * matrix *= 2;
 * auto sum = matrix + matrix;
 * @endcode
 *
 * @section openmp_usage OpenMP Usage
 * @code
 * // For use inside OpenMP parallel regions, disable SIMD
 * #define JIARRAY_USE_SIMD 0
 * #include "JIArray.h"
 *
 * #pragma omp parallel for
 * for (int i = 0; i < n; i++) {
 *     array(i) = compute(i);  // Safe: no nested parallelism
 * }
 * @endcode
 *
 * @note The storage order is determined by the JIARRAY_COLUMN_MAJOR macro:
 *       - JIARRAY_COLUMN_MAJOR=0: Row-major (C-style)
 *       - JIARRAY_COLUMN_MAJOR=1: Column-major (Fortran-style)
 *
 * @warning When using JIArray inside OpenMP parallel regions, set JIARRAY_USE_SIMD=0
 *          to avoid nested parallelism overhead.
 * @note An array holds at most INT_MAX elements (checked at allocation, checkElementCount): positions are
 *       64-bit sums on the host and 32-bit unsigned sums on the device, exact below that bound.
 */
template <class T, size_t RANK, size_t... INTS>
class JIArray<T, RANK, std::index_sequence<INTS...>> {
private:
    // Compile-time checks
    static_assert(RANK > 0, "Array rank must be at least 1");
    // Note: default constructible check removed for CUDA compatibility with forward-declared types

    /// Storage order flag: true for row-major, false for column-major
    constexpr static bool is_row_major = (JIARRAY_COLUMN_MAJOR == 0);

    /// Dimension (0-based) whose stride is 1: the first in column-major, the last in row-major. Every array keeps
    /// it so (init, slice, reshape, expression results), and initByRankSize requires it.
    constexpr static int kUnitStrideRank = is_row_major ? RANK - 1 : 0;

    // Member variables
    // sumOfOffset is 64-bit and sits next to the pointer, so the object does not grow.
    int            nn          = 0;                      ///< Total number of elements
    int            allocated   = JIARRAY_ALLOCATED_NONE; ///< Allocation status flag
    T*             mm          = nullptr;                ///< Pointer to data storage
    std::ptrdiff_t sumOfOffset = 0;                      ///< Sum of offset x stride; 64-bit because with a large
                                                         ///< first index it passes INT_MAX long before nn does
    int            rankSize[RANK]{};                     ///< Stride for each dimension
    int            offset[RANK]{};                       ///< Index offset for each dimension
    int            sizes[RANK]{};                        ///< Size of each dimension

    // ========================================================================
    // Private helper methods
    // ========================================================================

    /**
     * @brief Allocate and value-initialise n elements.
     * @note A type with a non-trivial destructor is built in raw storage and
     *       released by freeElements, never by delete[]: under the MSVC ABI a
     *       delete[] of a class with a virtual destructor dispatches through
     *       its deleting destructor, and LLVM 22 sends it to the scalar one,
     *       which frees the first element instead of the allocation (the array
     *       cookie sits before it) and corrupts the heap. The storage still
     *       comes from the class's own operator new[] when it declares one.
     */
    static T* allocateElements(int n) {
        if constexpr (std::is_trivially_destructible_v<T>) {
            return new T[n]{};
        } else {
            void* raw  = allocateStorage(n);
            T*    data = static_cast<T*>(raw);
            int   i    = 0;
            try {
                for (; i < n; ++i) {
                    ::new (static_cast<void*>(data + i)) T{};
                }
            } catch (...) {
                destroyElements(data, i);
                releaseStorage(raw, n);
                throw;
            }
            return data;
        }
    }

    template <class U, class = void>
    struct HasClassArrayNew : std::false_type {};
    template <class U>
    struct HasClassArrayNew<U, std::void_t<decltype(U::operator new[](std::size_t{}))>> : std::true_type {};

    template <class U, class = void>
    struct HasUnsizedClassArrayDelete : std::false_type {};
    template <class U>
    struct HasUnsizedClassArrayDelete<U, std::void_t<decltype(U::operator delete[](static_cast<void*>(nullptr)))>>
        : std::true_type {};

    /// Raw storage for n elements, from the class's own operator new[] when it has one
    /// (e.g. a base that places its objects in CUDA managed memory), as new T[] would.
    static void* allocateStorage(int n) {
        const std::size_t bytes = sizeof(T) * static_cast<std::size_t>(n);
        if constexpr (HasClassArrayNew<T>::value) {
            return T::operator new[](bytes);
        } else {
            return ::operator new(bytes, std::align_val_t(alignof(T)));
        }
    }

    /// Return what allocateStorage gave for n elements to the matching deallocation function.
    static void releaseStorage(void* raw, int n) {
        if constexpr (HasClassArrayNew<T>::value) {
            if constexpr (HasUnsizedClassArrayDelete<T>::value) {
                T::operator delete[](raw);
            } else {
                T::operator delete[](raw, sizeof(T) * static_cast<std::size_t>(n));
            }
        } else {
            ::operator delete(raw, std::align_val_t(alignof(T)));
        }
    }

    /// Destroy the first n elements by their static type: no virtual dispatch.
    static void destroyElements(T* data, int n) {
        for (int i = n; i > 0; --i) {
            data[i - 1].T::~T();
        }
    }

    /// Release what allocateElements returned for n elements.
    static void freeElements(T* data, int n) {
        if constexpr (std::is_trivially_destructible_v<T>) {
            delete[] data;
        } else {
            destroyElements(data, n);
            releaseStorage(static_cast<void*>(data), n);
        }
    }

    /**
     * @brief Calculate linear index from multidimensional indices
     * @tparam Args Index types (must be integral)
     * @param indices Multidimensional indices
     * @return Linear index in memory
     * @note Uses manual loop unrolling for small ranks (≤ 4) for better performance
     */
    template <typename... Args>
    JIARRAY_HD inline std::ptrdiff_t calculateIndex(Args... indices) const {
        static_assert(sizeof...(indices) == RANK, "Number of indices must match array rank");
        static_assert(all_integral_v<Args...>, "All indices must be integral types");

        const int idx[] = {static_cast<int>(indices)...};
#ifdef __CUDA_ARCH__
        // 32-bit unsigned on the device: the sum may pass INT_MAX on the way but wraps, and the position it ends
        // at (below nn) comes out exact; 64-bit arithmetic here costs registers in hot kernels
        unsigned pos = static_cast<unsigned>(-sumOfOffset);
JIARRAY_UNROLL
        for (int i = 0; i < RANK; i++) {
            pos += static_cast<unsigned>(rankSize[i]) * static_cast<unsigned>(idx[i]);
        }
        return static_cast<int>(pos);
#else
        std::ptrdiff_t pos = -sumOfOffset;

        // The unit stride is a constant, not a load: with a runtime stride GCC cannot see that the fastest index
        // walks contiguous memory, so it keeps a multiply in every indirect access and, with the vectorizer on,
        // versions short loops on stride == 1 (CG2DMG::minv of SPHINCS ran 1.9x slower under plain -O3).
        if constexpr (RANK <= 4) {
JIARRAY_UNROLL
            for (int i = 0; i < RANK; i++) {
                JIARRAY_CHECK_BOUND(idx[i], offset[i], offset[i] + sizes[i] - 1);
                pos += (i == kUnitStrideRank) ? static_cast<std::ptrdiff_t>(idx[i])
                                              : static_cast<std::ptrdiff_t>(rankSize[i]) * idx[i];
            }
        } else {
            for (int i = 0; i < RANK; i++) {
                JIARRAY_CHECK_BOUND(idx[i], offset[i], offset[i] + sizes[i] - 1);
                pos += (i == kUnitStrideRank) ? static_cast<std::ptrdiff_t>(idx[i])
                                              : static_cast<std::ptrdiff_t>(rankSize[i]) * idx[i];
            }
        }

        return pos;
#endif
    }

    /**
     * @brief Calculate stride sizes for each dimension based on storage order
     * @param dimensions Array of dimension sizes
     * @note For row-major: rightmost dimension has stride 1
     *       For column-major: leftmost dimension has stride 1
     */
    constexpr void calculateRankSize(const int dimensions[RANK]) {
        if constexpr (is_row_major) {
            // Row-major: rightmost dimension has stride 1
            rankSize[RANK - 1] = 1;
            if constexpr (RANK > 1) {
JIARRAY_UNROLL
                for (int i = static_cast<int>(RANK) - 2; i >= 0; i--) {
                    rankSize[i] = rankSize[i + 1] * dimensions[i + 1];
                }
            }
        } else {
            // Column-major: leftmost dimension has stride 1
            rankSize[0] = 1;
            if constexpr (RANK > 1) {
JIARRAY_UNROLL
                for (int i = 1; i < RANK; i++) {
                    rankSize[i] = rankSize[i - 1] * dimensions[i - 1];
                }
            }
        }
    }

    /**
     * @brief Calculate memory offset for slice operation
     * @tparam INDEX Index types (must be integral)
     * @param index Indices specifying the slice position
     * @return Memory offset for the sliced subarray
     */
    template <typename... INDEX>
    inline int calculateSliceOffset(INDEX... index) const {
        constexpr int num_idx = sizeof...(INDEX);
        static_assert(num_idx < RANK, "Slice indices must be less than array rank");

        const int idx[] = {static_cast<int>(index)...};
        int       p_mm  = 0;

        if constexpr (is_row_major) {
JIARRAY_UNROLL
            for (int i = 0; i < num_idx; i++) {
                JIARRAY_CHECK_BOUND(idx[i], offset[i], offset[i] + sizes[i] - 1);
                p_mm += rankSize[i] * (idx[i] - offset[i]);
            }
        } else {
            int rank = RANK;
            for (int i = num_idx - 1; i >= 0; i--) {
                rank--;
                JIARRAY_CHECK_BOUND(idx[i], offset[rank], offset[rank] + sizes[rank] - 1);
                p_mm += rankSize[rank] * (idx[i] - offset[rank]);
            }
        }

        return p_mm;
    }

public:
    // ========================================================================
    // Type aliases for better interface
    // ========================================================================

    using value_type      = T;              ///< Element type
    using size_type       = int;            ///< Size type
    using difference_type = std::ptrdiff_t; ///< Difference type for iterators
    using reference       = T&;             ///< Reference type
    using const_reference = const T&;       ///< Const reference type
    using pointer         = T*;             ///< Pointer type
    using const_pointer   = const T*;       ///< Const pointer type

    /// Type alias for this instantiation
    using this_type = JIArray<T, RANK, std::index_sequence<INTS...>>;

    static constexpr size_t rank      = RANK;         ///< Array dimensionality
    static constexpr bool   row_major = is_row_major; ///< Storage order flag

    // ========================================================================
    // Constructors and destructor
    // ========================================================================

    /**
     * @brief Default constructor creates an empty array
     */
    JIArray() = default;

    /**
     * @brief Construct 1D array from initializer list
     * @param il Initializer list with elements
     * @note Only available for RANK == 1
     */
    JIArray(std::initializer_list<T> il) : JIArray(static_cast<int>(il.size())) {
        static_assert(RANK == 1, "Initializer list constructor only available for 1D arrays");
        std::copy(il.begin(), il.end(), mm);
    }

    /**
     * @brief Copy constructor — creates a non-owning view (shallow).
     * @param array Source array
     * @note Intended for slicing / return-by-value view passing.  The
     *       produced instance never owns memory (allocated = NONE); its
     *       destructor is a no-op.  Deep copy is only performed via the
     *       explicit `.copy()` method or the copy assignment operator
     *       (operator=(const this_type&)).
     */
    JIArray(const this_type& array) noexcept
        : nn(array.nn),
          allocated(JIARRAY_ALLOCATED_NONE),
          mm(array.mm),
          sumOfOffset(array.sumOfOffset) {
        std::copy(array.rankSize, array.rankSize + RANK, rankSize);
        std::copy(array.offset,   array.offset   + RANK, offset);
        std::copy(array.sizes,    array.sizes    + RANK, sizes);
    }

    /**
     * @brief Move constructor — transfers ownership.
     * @param other Source array; left empty (mm=nullptr, nn=0, allocated=NONE).
     * @note Required for safe return-by-value / struct-embedded members
     *       / containers.  The moved-from object is destructor-safe
     *       (no double-free) and can be reused via init().
     */
    JIArray(this_type&& other) noexcept
        : nn(other.nn),
          allocated(other.allocated),
          mm(other.mm),
          sumOfOffset(other.sumOfOffset) {
        std::copy(other.rankSize, other.rankSize + RANK, rankSize);
        std::copy(other.offset,   other.offset   + RANK, offset);
        std::copy(other.sizes,    other.sizes    + RANK, sizes);

        other.mm          = nullptr;
        other.nn          = 0;
        other.allocated   = JIARRAY_ALLOCATED_NONE;
        other.sumOfOffset = 0;
        std::fill(other.rankSize, other.rankSize + RANK, 0);
        std::fill(other.offset,   other.offset   + RANK, 0);
        std::fill(other.sizes,    other.sizes    + RANK, 0);
    }

    /**
     * @brief Construct (materialise) from an element-wise expression.
     * @tparam E Expression node type (see JIArrayExpr.h)
     * @note Allocates a result matching the expression's shape and evaluates
     *       the whole expression in a single fused pass — no per-operator
     *       temporaries.  Enables `zdouble1 d = a + b + c;`.
     */
    template <class E, std::enable_if_t<is_jiexpr_v<E>, int> = 0>
    JIArray(const E& expr) {
        initByRankSize(expr.size(), expr.rankSize(), expr.offset());
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] = expr.eval(i);
        }
    }

    /**
     * @brief Destructor — deallocates memory if this instance owns it.
     * @note Not virtual — JIArray is not designed for polymorphic use;
     *       keeping it non-virtual avoids a per-instance vptr (8 bytes)
     *       and lets the compiler default move operations cheaply.
     */
    ~JIArray() {
        destroy();
    }

    /**
     * @brief Construct array with specified dimensions
     * @tparam Args Dimension types (must be integral)
     * @param args Dimension sizes
     * @note Number of arguments must match RANK
     */
    template <typename... Args,
              typename = std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK)>>
    explicit JIArray(Args... args) {
        init(args...);
    }

    /**
     * @brief Construct array wrapping external memory
     * @param memory_ Pointer to external memory
     * @param args Dimension sizes
     */
    JIArray(T* memory_, index_size_t<INTS>... args) {
        static_assert(sizeof...(INTS) == RANK, "Number of dimensions must match rank");
        init(args..., memory_);
    }

    // ========================================================================
    // Initialization methods
    // ========================================================================

    /**
     * @brief Initialize with range specifications (first, end pairs)
     * @tparam INTS2 Integer types for range specifications
     * @param array_sizes Alternating first and end values for each dimension
     * @note Expects 2*RANK arguments: first1, end1, first2, end2, ...; each range is
     *       [first, end) when JIARRAY_OFFSET is 0 and [first, end] when it is 1, like ffor
     *       and like JICudaArray::init0. first == end (0-based) allocates nothing.
     *
     * @code
     * zint2 arr;
     * arr.init0(1, 3, 1, 4);  // 1-based: a 3x4 array with indices [1:3, 1:4]; 0-based: 2x3, [1, 3) x [1, 4)
     * @endcode
     */
    template <typename... INTS2>
    std::enable_if_t<(sizeof...(INTS2) == 2 * RANK), void>
    init0(INTS2... array_sizes) {
        static_assert(all_integral_v<INTS2...>, "All size parameters must be integral");

        const int temp_size[] = {static_cast<int>(array_sizes)...};
        int       dimensions[RANK];
        int       offsets[RANK];

JIARRAY_UNROLL
        for (int i = 0; i < RANK; i++) {
            dimensions[i] = temp_size[2 * i + 1] - temp_size[2 * i] + JIARRAY_OFFSET;
            offsets[i]    = temp_size[2 * i];
        }

        init(dimensions);
        setOffsets(offsets);
    }

    /**
     * @brief Initialize array with specified dimensions
     * @tparam Args Dimension types (must be integral)
     * @param array_sizes Size of each dimension
     * @note Allocates new memory and uses default offset (JIARRAY_OFFSET)
     */
    template <typename... Args>
    std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK), void>
    init(Args... array_sizes) {
        const int dimensions[] = {static_cast<int>(array_sizes)...};
        init(dimensions);
    }

    /**
     * @brief Initialize array with dimension array
     * @param dimensions Array of dimension sizes
     * @note Destroys existing data if any, allocates new memory
     */
    void init(const int dimensions[RANK]) {
        destroy();

        // Check for zero dimensions
        for (int i = 0; i < RANK; i++) {
            if (dimensions[i] == 0)
                return;
        }

        calculateRankSize(dimensions);

        // Initialize offsets
        std::fill(offset, offset + RANK, JIARRAY_OFFSET);

        // Calculate total size and sum of offsets
        nn = checkElementCount(dimensions, RANK);

        sumOfOffset = 0;
        for (int i = 0; i < RANK; i++) {
            sumOfOffset += static_cast<std::ptrdiff_t>(offset[i]) * rankSize[i];
        }

        mm        = allocateElements(nn);
        allocated = JIARRAY_ALLOCATED_ALL;
        std::copy(dimensions, dimensions + RANK, sizes);
    }

    /**
     * @brief Initialize array to wrap external memory
     * @param array_sizes Dimension sizes
     * @param memory_ Pointer to external memory buffer
     * @note Array will not own the memory and won't deallocate it
     */
    void init(index_size_t<INTS>... array_sizes, T* memory_) {
        JIARRAY_CHECK_NOT_ALLOCATED();

        const int dimensions[] = {static_cast<int>(array_sizes)...};
        nn                     = (array_sizes * ...);
        mm                     = memory_;

        calculateRankSize(dimensions);

        std::fill(offset, offset + RANK, JIARRAY_OFFSET);

        sumOfOffset = 0;
        for (int i = 0; i < RANK; i++) {
            sumOfOffset += static_cast<std::ptrdiff_t>(offset[i]) * rankSize[i];
        }

        allocated = JIARRAY_ALLOCATED_RANKSIZE_OFFSET;
        std::copy(dimensions, dimensions + RANK, sizes);
    }

    /**
     * @brief Initialize by directly specifying rank sizes and offsets (advanced)
     * @param size Total number of elements
     * @param rankSizes Array of stride values for each dimension
     * @param offsets Array of index offsets for each dimension
     * @param memory Pointer to memory buffer
     * @note This is an advanced method for creating array views
     * @note The fastest dimension (the first in column-major, the last in row-major) must have stride 1;
     *       element access relies on it. JIARRAY_DEBUG checks it for a non-empty array.
     */
    void initByRankSize(int size, const int* rankSizes, const int* offsets, T* memory) {
        JIARRAY_CHECK_NOT_ALLOCATED();
        if (size > 0) {
            JIARRAY_CHECK_SIZE(rankSizes[kUnitStrideRank], 1);
        }

        nn          = size;
        sumOfOffset = 0;

        for (int i = 0; i < RANK; i++) {
            rankSize[i] = rankSizes[i];
            offset[i]   = offsets[i];
            sumOfOffset += static_cast<std::ptrdiff_t>(offset[i]) * rankSize[i];
        }

        mm        = memory;
        allocated = JIARRAY_ALLOCATED_NONE;

        // Reconstruct sizes from rank information
        if constexpr (is_row_major) {
            sizes[0] = (nn != 0 && rankSize[0] != 0) ? nn / rankSize[0] : 0;
            for (int i = 1; i < RANK; i++) {
                sizes[i] = (rankSize[i] != 0) ? rankSize[i - 1] / rankSize[i] : 0;
            }
        } else {
            for (int i = 0; i < RANK - 1; i++) {
                sizes[i] = (rankSize[i] != 0) ? rankSize[i + 1] / rankSize[i] : 0;
            }
            sizes[RANK - 1] = (nn != 0 && rankSize[RANK - 1] != 0) ? nn / rankSize[RANK - 1] : 0;
        }
    }

    /**
     * @brief Initialize by rank sizes with new memory allocation
     * @param size Total number of elements
     * @param rankSizes Array of stride values
     * @param offsets Array of index offsets
     */
    void initByRankSize(int size, const int* rankSizes, const int* offsets) {
        destroy();
        if (size == 0)
            return;

        mm = allocateElements(size);
        initByRankSize(size, rankSizes, offsets, mm);
        allocated = JIARRAY_ALLOCATED_ALL;
    }

    // ========================================================================
    // Memory management
    // ========================================================================

    /**
     * @brief Destroy array and deallocate memory if owned.
     * @note Resets every metadata field so the instance is safe to reuse
     *       via init() and matches the post-move "empty" state.  Previous
     *       versions left stride/size/offset stale — callers relying on
     *       `getSizeOfRank()` after destroy() would observe garbage.
     */
    void destroy() {
        if (allocated != JIARRAY_ALLOCATED_NONE) {
            if ((allocated & JIARRAY_ALLOCATED_MEMORY) != 0 && mm != nullptr) {
                freeElements(mm, nn);
            }
        }
        mm          = nullptr;
        allocated   = JIARRAY_ALLOCATED_NONE;
        nn          = 0;
        sumOfOffset = 0;
        std::fill(rankSize, rankSize + RANK, 0);
        std::fill(offset,   offset   + RANK, 0);
        std::fill(sizes,    sizes    + RANK, 0);
    }

    /**
     * @brief Erase array completely (alias for destroy()).
     * @note Retained for API compatibility.  Identical to destroy().
     */
    void erase() {
        destroy();
    }

    // ========================================================================
    // Offset and size management
    // ========================================================================

    /**
     * @brief Set index offsets for all dimensions
     * @tparam Args Offset types (must be integral)
     * @param offsets Offset value for each dimension
     * @note Updates internal stride calculations
     */
    template <typename... Args>
    JIARRAY_HD std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK), void> inline setOffsets(Args... offsets) noexcept {
        const int tempOffsets[] = {static_cast<int>(offsets)...};
        setOffsets(tempOffsets);
    }

    /**
     * @brief Set index offsets from array
     * @param offsets Array of offset values
     */
    JIARRAY_HD inline void setOffsets(const int offsets[RANK]) noexcept {
        std::copy(offsets, offsets + RANK, offset);
        sumOfOffset = 0;
        for (int i = 0; i < RANK; i++) {
            sumOfOffset += static_cast<std::ptrdiff_t>(rankSize[i]) * offset[i];
        }
    }

    /**
     * @brief Resize array if dimensions differ
     * @tparam Args Size types (must be integral)
     * @param array_sizes New dimension sizes
     * @note Only reallocates if sizes actually changed
     */
    template <typename... Args>
    std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK), void>
    setSize(Args... array_sizes) {
        const int dimensions[] = {static_cast<int>(array_sizes)...};

        // Check if sizes are the same
        bool same = std::equal(sizes, sizes + RANK, dimensions);

        if (same)
            return;

        destroy();
        init(array_sizes...);
    }

    // ========================================================================
    // Slicing operations with proper const-correctness
    // ========================================================================

    /**
     * @brief Create a mutable view (slice) of the array
     * @tparam INDEX Index types (must be integral)
     * @param index Indices specifying which slice to extract
     * @return Lower-dimensional array view
     * @note Returns a view that shares memory with the original array
     *
     * @code
     * zint3 arr(10, 20, 30);
     * zint2 slice1 = arr.slice(5);      // Extract arr(5, :, :)
     * zint1 slice2 = arr.slice(5, 10);  // Extract arr(5, 10, :)
     * @endcode
     */
    template <typename... INDEX>
    JIARRAY_HD inline JIArray<T, RANK - sizeof...(INDEX)> slice(INDEX... index) {
        constexpr int RANK2 = RANK - sizeof...(INDEX);
        static_assert(RANK2 > 0, "Slice rank must be at least 1");
        static_assert(sizeof...(INDEX) < RANK, "Number of slice indices must be less than rank");
        constexpr int num_idx = sizeof...(INDEX);

        int p_mm = calculateSliceOffset(index...);

        auto array = JIArray<T, RANK2>();
        if constexpr (is_row_major) {
            array.initByRankSize(rankSize[num_idx - 1], rankSize + num_idx, offset + num_idx,
                                 mm + p_mm);
        } else {
            array.initByRankSize(rankSize[RANK2], rankSize, offset, mm + p_mm);
        }
        return array;
    }

    /**
     * @brief Create a const view (slice) of the array
     * @tparam INDEX Index types (must be integral)
     * @param index Indices specifying which slice to extract
     * @return Lower-dimensional const array view
     * @note Returns a const view that prevents modification of the original data
     */
    template <typename... INDEX>
    JIARRAY_HD inline const JIArray<T, RANK - sizeof...(INDEX)> slice(INDEX... index) const {
        constexpr int RANK2 = RANK - sizeof...(INDEX);
        static_assert(RANK2 > 0, "Slice rank must be at least 1");
        static_assert(sizeof...(INDEX) < RANK, "Number of slice indices must be less than rank");
        constexpr int num_idx = sizeof...(INDEX);

        int p_mm = calculateSliceOffset(index...);

        auto array = JIArray<T, RANK2>();
        if constexpr (is_row_major) {
            array.initByRankSize(rankSize[num_idx - 1], rankSize + num_idx, offset + num_idx,
                                 const_cast<T*>(mm) + p_mm);
        } else {
            array.initByRankSize(rankSize[RANK2], rankSize, offset, const_cast<T*>(mm) + p_mm);
        }
        return array;
    }

    // ========================================================================
    // Accessors and properties
    // ========================================================================

    /**
     * @brief Check if array has been allocated
     * @return true if array owns or references memory
     */
    JIARRAY_HD inline bool isAllocated() const noexcept {
        return allocated != JIARRAY_ALLOCATED_NONE;
    }

    /**
     * @brief Get pointer to memory at specified offset
     * @param idx Linear offset from array start
     * @return Pointer to memory location
     */
    JIARRAY_HD inline T* getMemory(int idx = 0) noexcept {
        return mm + idx;
    }

    /// @overload
    JIARRAY_HD inline const T* getMemory(int idx = 0) const noexcept {
        return mm + idx;
    }

    /**
     * @brief Get raw pointer to data
     * @return Pointer to first element
     */
    JIARRAY_HD inline T* data() noexcept {
        return mm;
    }

    /// @overload
    JIARRAY_HD inline const T* data() const noexcept {
        return mm;
    }

    /**
     * @brief Get total number of elements
     * @return Total element count
     */
    JIARRAY_HD inline const int& size() const noexcept {
        return nn;
    }

    /// @overload
    JIARRAY_HD inline int getSize() const noexcept {
        return nn;
    }

    /**
     * @brief Get array of stride values
     * @return Pointer to rankSize array
     */
    JIARRAY_HD inline const int* getRankSize() const noexcept {
        return rankSize;
    }

    /**
     * @brief Get array of dimension sizes
     * @return Pointer to sizes array
     */
    JIARRAY_HD inline const int* getSizeOfRank() const noexcept {
        return sizes;
    }

    /**
     * @brief Get size of specific dimension
     * @param rank Dimension number (1-based or 0-based depending on JIARRAY_OFFSET)
     * @return Size of specified dimension
     */
    JIARRAY_HD inline const int& getSize(int rank) const {
        JIARRAY_CHECK_BOUND(rank, JIARRAY_OFFSET, JIARRAY_OFFSET + RANK - 1);
        return sizes[rank - JIARRAY_OFFSET];
    }

    /**
     * @brief Get array of index offsets
     * @return Pointer to offset array
     */
    JIARRAY_HD inline const int* getOffset() const noexcept {
        return offset;
    }

    /**
     * @brief Get offset for specific dimension
     * @param rank Dimension number
     * @return Offset value for specified dimension
     */
    JIARRAY_HD inline const int& getOffset(int rank) const noexcept {
        return offset[rank - JIARRAY_OFFSET];
    }

    // ========================================================================
    // Element access operators
    // ========================================================================

    /**
     * @brief Access element with bounds checking
     * @tparam Args Index types (must be integral)
     * @param index Multidimensional indices
     * @return Reference to element
     * @note Performs bounds checking in debug mode
     */
    template <typename... Args,
              typename = std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK)>>
    JIARRAY_HD inline T& at(Args... index) {
        const std::ptrdiff_t pos = calculateIndex(index...);
        return mm[pos];
    }

    /// @overload
    template <typename... Args,
              typename = std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK)>>
    JIARRAY_HD inline const T&
    at(Args... index) const {
        const std::ptrdiff_t pos = calculateIndex(index...);
        return mm[pos];
    }

    /**
     * @brief Function call operator for element access
     * @tparam Args Index types (must be integral)
     * @param index Multidimensional indices
     * @return Reference to element
     */
    template <typename... Args,
              typename = std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK)>>
    JIARRAY_HD inline const T& operator()(Args... index) const {
        return at(index...);
    }

    /// @overload
    template <typename... Args,
              typename = std::enable_if_t<all_integral_v<Args...> && (sizeof...(Args) == RANK)>>
    JIARRAY_HD inline T& operator()(Args... index) {
        return at(index...);
    }

    // Concrete per-rank overloads: debugger expression evaluators (lldb/gdb)
    // cannot deduce variadic-template calls, so a(i,j,k) in a Watch window
    // needs these. Only the matching-rank overload is ever instantiated.
    JIARRAY_HD inline T& operator()(int i) { return at(i); }
    JIARRAY_HD inline T& operator()(int i, int j) { return at(i, j); }
    JIARRAY_HD inline T& operator()(int i, int j, int k) { return at(i, j, k); }
    JIARRAY_HD inline T& operator()(int i, int j, int k, int l) { return at(i, j, k, l); }
    JIARRAY_HD inline T& operator()(int i, int j, int k, int l, int m) { return at(i, j, k, l, m); }
    JIARRAY_HD inline T& operator()(int i, int j, int k, int l, int m, int n) { return at(i, j, k, l, m, n); }
    JIARRAY_HD inline const T& operator()(int i) const { return at(i); }
    JIARRAY_HD inline const T& operator()(int i, int j) const { return at(i, j); }
    JIARRAY_HD inline const T& operator()(int i, int j, int k) const { return at(i, j, k); }
    JIARRAY_HD inline const T& operator()(int i, int j, int k, int l) const { return at(i, j, k, l); }
    JIARRAY_HD inline const T& operator()(int i, int j, int k, int l, int m) const { return at(i, j, k, l, m); }
    JIARRAY_HD inline const T& operator()(int i, int j, int k, int l, int m, int n) const { return at(i, j, k, l, m, n); }

    /**
     * @brief Access element using FastArray index
     * @param idx FastArray containing indices
     * @return Reference to element
     */
    JIARRAY_HD inline T& operator()(const FastArray<int, RANK>& idx) {
        std::ptrdiff_t pos = -sumOfOffset;

        // idx[i] is 0-based flat access, so it is right for any JIARRAY_OFFSET.
        for (int i = 0; i < RANK; i++) {
            JIARRAY_CHECK_BOUND(idx[i], offset[i], offset[i] + sizes[i] - 1);
            pos += static_cast<std::ptrdiff_t>(rankSize[i]) * idx[i];
        }

        return mm[pos];
    }

    /// @overload
    JIARRAY_HD inline const T& operator()(const FastArray<int, RANK>& idx) const {
        return const_cast<this_type&>(*this)(idx);
    }

    /// @brief Array subscript operator (for 1D access by flat index).
    JIARRAY_HD inline T& operator[](size_t index) {
        return mm[index];
    }

    /// @brief Const array subscript operator.
    JIARRAY_HD inline const T& operator[](size_t index) const {
        return mm[index];
    }

    /**
     * @brief Get pointer to subarray at specified indices
     * @tparam INDEX Index types (must be integral)
     * @param index Partial indices
     * @return Pointer to memory location
     * @note Number of indices must be between 1 and RANK
     */
    template <typename... INDEX>
    JIARRAY_HD inline std::enable_if_t<all_integral_v<INDEX...>, T*>
    data(INDEX... index) {
        constexpr int num_idx = sizeof...(index);
        static_assert(num_idx >= 1 && num_idx <= RANK, "Number of indices must be between 1 and RANK");

        const int idx[] = {static_cast<int>(index)...};
        int       pos   = 0;

        if constexpr (is_row_major) {
            for (int i = 0; i < num_idx; i++) {
                pos += rankSize[i] * (idx[i] - offset[i]);
            }
        } else {
            int rank = RANK;
            for (int i = num_idx - 1; i >= 0; i--) {
                --rank;
                pos += rankSize[rank] * (idx[i] - offset[rank]);
            }
        }

        return mm + pos;
    }

    /// @overload
    template <typename... INDEX>
    JIARRAY_HD inline std::enable_if_t<all_integral_v<INDEX...>, const T*>
    data(INDEX... index) const {
        return const_cast<this_type&>(*this).data(index...);
    }

    // ========================================================================
    // Reshape
    // ========================================================================

    /**
     * @brief Reshape array to different dimensionality
     * @tparam INTS2 New dimension types
     * @param sizes New dimension sizes
     * @return Reshaped array view
     * @note Total element count must remain the same
     */
    template <typename... INTS2>
    JIARRAY_HD inline std::enable_if_t<all_integral_v<INTS2...>, JIArray<T, sizeof...(INTS2)>>
    reshape(INTS2... sizes) {

        int total_size = (1 * ... * sizes);

        JIARRAY_CHECK_SIZE(nn, total_size);

        constexpr int     RANK2 = sizeof...(INTS2);
        JIArray<T, RANK2> array;
        array.init(sizes..., getMemory());
        return array;
    }

    // ========================================================================
    // Assignment operators
    // ========================================================================

    /**
     * @brief Assign from initializer list
     * @param list Initializer list of values
     * @return Reference to this array
     */
    JIARRAY_HD inline this_type& operator=(const std::initializer_list<T>& list) {
        JIARRAY_CHECK_SIZE(nn, list.size());
        std::copy(list.begin(), list.end(), mm);
        return *this;
    }

    /**
     * @brief Assign scalar value to all elements
     * @param val Value to assign
     * @return Reference to this array
     */
    JIARRAY_HD inline this_type& operator=(const T& val) {
        assert(nn > 0);
        std::fill(mm, mm + nn, val);
        return *this;
    }

    /**
     * @brief Assign from std::vector
     * @param val Vector of values
     * @return Reference to this array
     * @note If array is empty, initializes to match vector size
     */
    JIARRAY_HD inline this_type& operator=(const std::vector<T>& val) {
        if (nn == 0) {
            int dimensions[RANK];
            std::fill(dimensions, dimensions + RANK, 1);
            dimensions[RANK - 1] = static_cast<int>(val.size());
            init(dimensions);
        } else {
            JIARRAY_CHECK_SIZE(nn, val.size());
        }

        std::copy(val.begin(), val.end(), mm);
        return *this;
    }

    template <typename T2, int Offset2, size_t NN>
    JIARRAY_HD inline this_type& operator=(const FastArrayBase<T2, Offset2, NN>& val) {
        if (nn == 0) {
            int dimensions[RANK];
            std::fill(dimensions, dimensions + RANK, 1);
            dimensions[RANK - 1] = static_cast<int>(val.size());
            init(dimensions);
        } else {
            JIARRAY_CHECK_SIZE(nn, val.size());
        }

        std::copy(val.data(), val.data() + val.size(), mm);
        return *this;
    }

    /**
     * @brief Assign from C-style array
     * @param array Pointer to source array
     * @return Reference to this array
     */
    JIARRAY_HD inline this_type& operator=(const T* array) {
        assert(nn > 0);
        std::copy(array, array + nn, mm);
        return *this;
    }

    /**
     * @brief Copy assignment — deep copy.
     * @param array Source array
     * @return Reference to this array
     * @note This is the explicit "copy operator": array-to-array assignment
     *       materialises a full element-wise copy.  If this instance is
     *       uninitialised, it is allocated to match `array`'s shape first.
     *       Shape mismatch is asserted (debug-only) — no silent resize.
     *       For a one-shot deep copy of a temporary, prefer `a.copy()` to
     *       avoid the extra default-construct/destruct roundtrip.
     */
    JIARRAY_HD inline this_type& operator=(const this_type& array) {
        if (this == &array) return *this;
        // If source is empty (default-constructed), reset this to empty.
        // Avoids reading `nn` bytes from array.data() == nullptr when used
        // as e.g. std::vector::assign(N, default_value).
        if (array.mm == nullptr || array.nn == 0) {
            destroy();
            return *this;
        }
        if (allocated == JIARRAY_ALLOCATED_NONE && mm == nullptr) {
            initByRankSize(array.getSize(), array.getRankSize(), array.getOffset());
        } else {
            JIARRAY_CHECK_SIZE(nn, array.getSize());
            auto arraySizeOfRank = array.getSizeOfRank();
            auto arrayOffset     = array.getOffset();
            for (int rank = 0; rank < RANK; ++rank) {
                assert(sizes[rank] == arraySizeOfRank[rank]);
                assert(offset[rank] == arrayOffset[rank]);
            }
        }

        auto arrayMemory = array.data();
        std::copy(arrayMemory, arrayMemory + nn, mm);
        return *this;
    }

    /**
     * @brief Move assignment — transfers ownership from an rvalue.
     * @param other Source array (left empty after the call).
     * @return Reference to this array.
     * @note Paired with the move constructor; required for NRVO-safe
     *       return-by-value into an already-initialised target and for
     *       vector/container-based storage of structs containing JIArray.
     *       After the move, `other` holds no memory.
     * @note The lvalue ref-qualifier (`&`) is deliberate: it removes this
     *       overload from consideration when `*this` is an rvalue — e.g.
     *       `a.slice(i) = expr`, where `slice()` yields a temporary view.
     *       Such an assignment falls through to copy assignment, which
     *       writes element-wise through the view into the underlying buffer
     *       instead of hijacking the doomed temporary's pointer.
     */
    JIARRAY_HD inline this_type& operator=(this_type&& other) & noexcept {
        if (this == &other) return *this;

        // Ownership guard: a non-owning `other` (view) has nothing to steal.
        // If `this` already owns memory, copy elements through rather than
        // adopting `other`'s pointer (which would orphan this->mm). `this`
        // being already allocated means copy assignment takes the std::copy
        // path with no reallocation, so `noexcept` is preserved.
        if (other.allocated == JIARRAY_ALLOCATED_NONE &&
            allocated      != JIARRAY_ALLOCATED_NONE) {
            return operator=(static_cast<const this_type&>(other));
        }

        destroy();

        nn          = other.nn;
        mm          = other.mm;
        allocated   = other.allocated;
        sumOfOffset = other.sumOfOffset;
        std::copy(other.rankSize, other.rankSize + RANK, rankSize);
        std::copy(other.offset,   other.offset   + RANK, offset);
        std::copy(other.sizes,    other.sizes    + RANK, sizes);

        other.mm          = nullptr;
        other.nn          = 0;
        other.allocated   = JIARRAY_ALLOCATED_NONE;
        other.sumOfOffset = 0;
        std::fill(other.rankSize, other.rankSize + RANK, 0);
        std::fill(other.offset,   other.offset   + RANK, 0);
        std::fill(other.sizes,    other.sizes    + RANK, 0);

        return *this;
    }

    /**
     * @brief Assign from an element-wise expression (fused, single pass).
     * @tparam E Expression node type (see JIArrayExpr.h)
     * @note Evaluates the whole expression once into this array's storage with
     *       no per-operator temporaries.  If this array is empty it is
     *       allocated to the expression's shape; otherwise the sizes must
     *       match.  Element-wise semantics make in-place aliasing (e.g.
     *       `a = a + b`) safe.
     */
    template <class E, std::enable_if_t<is_jiexpr_v<E>, int> = 0>
    inline this_type& operator=(const E& expr) {
        if (mm == nullptr) {
            initByRankSize(expr.size(), expr.rankSize(), expr.offset());
        } else {
            JIARRAY_CHECK_SIZE(nn, expr.size());
        }
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] = expr.eval(i);
        }
        return *this;
    }

    // ========================================================================
    // Statistical operations - with conditional SIMD
    // ========================================================================

    /**
     * @brief Calculate arithmetic mean of all elements
     * @return Average value
     * @note Requires T to be arithmetic type
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline T average() const {
        static_assert(std::is_arithmetic_v<T>, "Average requires arithmetic type");
        T result = T{};

        // Conditional SIMD based on JIARRAY_USE_SIMD
        JIARRAY_SIMD_REDUCTION(+, result)
        for (int i = 0; i < nn; ++i) {
            result += mm[i];
        }
        return result / nn;
    }

    /**
     * @brief Calculate sum of all elements
     * @return Sum of elements
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline T sum() const {
        T result = T{};
        JIARRAY_SIMD_REDUCTION(+, result)
        for (int i = 0; i < nn; ++i) {
            result += mm[i];
        }
        return result;
    }

    /**
     * @brief Find maximum element value
     * @return Maximum value
     */
    JIARRAY_HD inline T max() const {
        assert(nn > 0);
        return *std::max_element(mm, mm + nn);
    }

    /**
     * @brief Find minimum element value
     * @return Minimum value
     */
    JIARRAY_HD inline T min() const {
        assert(nn > 0);
        return *std::min_element(mm, mm + nn);
    }

    // ========================================================================
    // Comparison operators
    // ========================================================================

    /**
     * @brief Element-wise equality comparison
     * @param array Array to compare with
     * @return true if all elements are equal
     */
    JIARRAY_HD inline bool operator==(const this_type& array) const {
        if (nn != array.nn)
            return false;
        return std::equal(mm, mm + nn, array.mm);
    }

    /**
     * @brief Element-wise inequality comparison
     * @param array Array to compare with
     * @return true if any element differs
     */
    JIARRAY_HD inline bool operator!=(const this_type& array) const {
        return !(*this == array);
    }

    // ========================================================================
    // Arithmetic operators - with conditional SIMD
    // ========================================================================

    /**
     * @brief Add scalar to all elements in-place
     * @param val Scalar value to add
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator+=(const T& val) {
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] += val;
        }
        return *this;
    }

    /**
     * @brief Add another array element-wise in-place
     * @param array Array to add
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator+=(const this_type& array) {
        JIARRAY_CHECK_SIZE(nn, array.nn);
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] += array.mm[i];
        }
        return *this;
    }

    /**
     * @brief Subtract another array element-wise in-place
     * @param array Array to subtract
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator-=(const this_type& array) {
        JIARRAY_CHECK_SIZE(nn, array.nn);
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] -= array.mm[i];
        }
        return *this;
    }

    /**
     * @brief Multiply all elements by scalar in-place
     * @param val Scalar multiplier
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator*=(const T& val) {
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] *= val;
        }
        return *this;
    }

    /**
     * @brief Element-wise multiplication in-place
     * @param array Array to multiply with
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator*=(const this_type& array) {
        JIARRAY_CHECK_SIZE(nn, array.nn);
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] *= array.mm[i];
        }
        return *this;
    }

    /**
     * @brief Divide all elements by scalar in-place
     * @param val Scalar divisor
     * @note For floating-point types, uses reciprocal multiplication for performance
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline void operator/=(const T& val) {
        static_assert(std::is_floating_point_v<T> || std::is_integral_v<T>,
                      "Division requires arithmetic type");
        if constexpr (std::is_floating_point_v<T>) {
            const T rval = T{1} / val;
            JIARRAY_SIMD_LOOP
            for (int i = 0; i < nn; ++i) {
                mm[i] *= rval;
            }
        } else {
            JIARRAY_SIMD_LOOP
            for (int i = 0; i < nn; ++i) {
                mm[i] /= val;
            }
        }
    }

    /**
     * @brief Element-wise division in-place
     * @param array Array to divide by
     * @return Reference to this array
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline this_type& operator/=(const this_type& array) {
        JIARRAY_CHECK_SIZE(nn, array.nn);
        JIARRAY_SIMD_LOOP
        for (int i = 0; i < nn; ++i) {
            mm[i] /= array.mm[i];
        }
        return *this;
    }

    // ========================================================================
    // Element-wise `+ - * /` (array/array, array/scalar) and unary `-` are
    // provided as **lazy expression templates** in JIArrayExpr.h: a whole
    // expression like `d = a + b + c` evaluates in one fused pass on
    // assignment/construction, with no per-operator temporaries.  The in-place
    // `+= -= *= /=` operators above remain eager single-pass fast paths.
    // ========================================================================

    // ========================================================================
    // Additional mathematical operations - with conditional SIMD
    // ========================================================================

    /**
     * @brief Calculate sum of squared elements
     * @return Sum of squares
     * @note Returns double for numerical stability
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD inline double sqsum() const {
        double result = 0;
        JIARRAY_SIMD_REDUCTION(+, result)
        for (int i = 0; i < nn; ++i) {
            result += mm[i] * mm[i];
        }
        return result;
    }

    /**
     * @brief Compute dot product of two arrays
     * @param array1 First array
     * @param array2 Second array
     * @return Dot product value
     * @note Arrays must have same dimensions and offsets
     * @note SIMD can be controlled via JIARRAY_USE_SIMD macro
     */
    JIARRAY_HD friend inline T dot(const this_type& array1, const this_type& array2) {
        JIARRAY_CHECK_SIZE(array1.nn, array2.nn);
        for (int rank = 0; rank < RANK; ++rank) {
            assert(array1.sizes[rank] == array2.sizes[rank]);
            assert(array1.offset[rank] == array2.offset[rank]);
        }

        T result = T{};
        JIARRAY_SIMD_REDUCTION(+, result)
        for (int i = 0; i < array1.nn; ++i) {
            result += array1.mm[i] * array2.mm[i];
        }
        return result;
    }

    // ========================================================================
    // Search operations
    // ========================================================================

    /**
     * @brief Check if array contains specified value
     * @param item Value to search for
     * @return true if item is found
     */
    JIARRAY_HD inline bool contains(const T& item) const {
        return std::find(mm, mm + nn, item) != (mm + nn);
    }

    /**
     * @brief Find first occurrence of value
     * @param item Value to search for
     * @return For 1D: linear index; For ND: FastArray with multidimensional indices
     * @note Returns offset-adjusted indices, or -1+OFFSET if not found
     */
    JIARRAY_HD inline auto findFirst(const T& item) const {
        if constexpr (RANK == 1) {
            auto it = std::find(mm, mm + nn, item);
            if (it == mm + nn)
                return (-1 + JIARRAY_OFFSET);
            return static_cast<int>(std::distance(mm, it)) + offset[0];
        } else {
            auto it = std::find(mm, mm + nn, item);

            FastArray<int, RANK> location;
            location = (-1 + JIARRAY_OFFSET);

            if (it == mm + nn)
                return location;

            int loc = static_cast<int>(std::distance(mm, it));

            // Convert linear index to multidimensional indices
            for (int rank = RANK - 1; rank > 0; --rank) {
                location.mm[rank] = loc / rankSize[rank];
                loc -= (location.mm[rank]) * rankSize[rank];
            }
            location.mm[0] = loc;

            // Apply offsets
            for (int rank = 0; rank < RANK; ++rank) {
                location.mm[rank] += offset[rank];
            }

            return location;
        }
    }

    /**
     * @brief Find location of maximum element
     * @return FastArray containing multidimensional indices of maximum element
     */
    JIARRAY_HD inline FastArray<int, RANK> maxloc() const {
        assert(nn > 0);
        auto it     = std::max_element(mm, mm + nn);
        int  maxloc = static_cast<int>(std::distance(mm, it));

        FastArray<int, RANK> maxLocation;

        // Convert linear index to multidimensional indices
        for (int rank = RANK - 1; rank > 0; --rank) {
            maxLocation.mm[rank] = maxloc / rankSize[rank];
            maxloc -= (maxLocation.mm[rank]) * rankSize[rank];
        }
        maxLocation.mm[0] = maxloc;

        // Apply offsets
        for (int rank = 0; rank < RANK; ++rank) {
            maxLocation.mm[rank] += offset[rank];
        }

        return maxLocation;
    }

    /**
     * @brief Find location of maximum element within range
     * @param from Start index (inclusive)
     * @param to End index (exclusive or inclusive depending on JIARRAY_OFFSET)
     * @return FastArray containing multidimensional indices of maximum element
     */
    JIARRAY_HD inline FastArray<int, RANK> maxloc(int from, int to) const {
        assert(from >= JIARRAY_OFFSET && to <= nn + JIARRAY_OFFSET);
        auto it     = std::max_element(mm + from - JIARRAY_OFFSET, mm + to - JIARRAY_OFFSET);
        int  maxloc = static_cast<int>(std::distance(mm, it));

        FastArray<int, RANK> maxLocation;

        for (int rank = RANK - 1; rank > 0; --rank) {
            maxLocation.mm[rank] = maxloc / rankSize[rank];
            maxloc -= maxLocation.mm[rank] * rankSize[rank];
        }
        maxLocation.mm[0] = maxloc;

        for (int rank = 0; rank < RANK; ++rank) {
            maxLocation.mm[rank] += offset[rank];
        }

        return maxLocation;
    }

    // ========================================================================
    // Utility methods
    // ========================================================================

    /**
     * @brief Create a deep copy of the array
     * @return New array with copied data
     */
    JIARRAY_HD inline this_type copy() const {
        this_type array;
        array = *this;
        return array;
    }

    /**
     * @brief Share memory with another array (create view)
     * @param array Source array to share memory with
     * @note This array must not be allocated before calling shareWith
     */
    JIARRAY_HD inline void shareWith(const this_type& array) {
        JIARRAY_CHECK_NOT_ALLOCATED();

        nn = array.nn;
        mm = array.mm;
        std::copy(array.rankSize, array.rankSize + RANK, rankSize);
        std::copy(array.offset, array.offset + RANK, offset);
        allocated   = JIARRAY_ALLOCATED_NONE;
        sumOfOffset = array.sumOfOffset;
        std::copy(array.sizes, array.sizes + RANK, sizes);
    }

    /**
     * @brief Convert array to std::vector
     * @return Vector containing copy of all elements
     */
    JIARRAY_HD inline std::vector<T> convertToVector() const {
        return std::vector<T>(mm, mm + nn);
    }

    // ========================================================================
    // Iterator implementation
    // ========================================================================

    // ========================================================================
    // Iterator implementation
    // ========================================================================

    /**
     * @class Iterator
     * @brief Random-access iterator for JIArray (non-const version)
     */
    class Iterator {
    public:
        using iterator_category = std::random_access_iterator_tag;
        using difference_type   = std::ptrdiff_t;
        using value_type        = T;
        using pointer           = T*;
        using reference         = T&;

        /// Singular iterator: forward iterators must be default-constructible (libc++'s
        /// std::stable_sort default-constructs them), and value-initialized ones compare equal.
        JIARRAY_HD constexpr Iterator() noexcept : m_ptr(nullptr) {
        }

        JIARRAY_HD constexpr explicit Iterator(pointer ptr) noexcept : m_ptr(ptr) {
        }

        // Arithmetic operators
        JIARRAY_HD constexpr Iterator operator+(difference_type n) const noexcept {
            return Iterator(m_ptr + n);
        }
        JIARRAY_HD constexpr Iterator operator-(difference_type n) const noexcept {
            return Iterator(m_ptr - n);
        }

        JIARRAY_HD constexpr Iterator& operator+=(difference_type n) noexcept {
            m_ptr += n;
            return *this;
        }
        JIARRAY_HD constexpr Iterator& operator-=(difference_type n) noexcept {
            m_ptr -= n;
            return *this;
        }

        JIARRAY_HD constexpr reference operator[](difference_type n) noexcept {
            return *(m_ptr + n);
        }

        JIARRAY_HD constexpr difference_type operator-(const Iterator& other) const noexcept {
            return m_ptr - other.m_ptr;
        }

        // Comparison operators
        JIARRAY_HD constexpr bool operator<(const Iterator& other) const noexcept {
            return m_ptr < other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator<=(const Iterator& other) const noexcept {
            return m_ptr <= other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator>(const Iterator& other) const noexcept {
            return m_ptr > other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator>=(const Iterator& other) const noexcept {
            return m_ptr >= other.m_ptr;
        }

        // Dereference operators
        JIARRAY_HD constexpr reference operator*() const noexcept {
            return *m_ptr;
        }
        JIARRAY_HD constexpr pointer operator->() const noexcept {
            return m_ptr;
        }

        // Increment/decrement operators
        JIARRAY_HD constexpr Iterator& operator++() noexcept {
            ++m_ptr;
            return *this;
        }
        JIARRAY_HD constexpr Iterator operator++(int) noexcept {
            Iterator tmp = *this;
            ++(*this);
            return tmp;
        }
        JIARRAY_HD constexpr Iterator& operator--() noexcept {
            --m_ptr;
            return *this;
        }
        JIARRAY_HD constexpr Iterator operator--(int) noexcept {
            Iterator tmp = *this;
            --(*this);
            return tmp;
        }

        // Equality operators
        JIARRAY_HD friend constexpr bool operator==(const Iterator& a, const Iterator& b) noexcept {
            return a.m_ptr == b.m_ptr;
        }
        JIARRAY_HD friend constexpr bool operator!=(const Iterator& a, const Iterator& b) noexcept {
            return a.m_ptr != b.m_ptr;
        }

    private:
        pointer m_ptr;
    };

    /**
     * @class ConstIterator
     * @brief Random-access const iterator for JIArray
     */
    class ConstIterator {
    public:
        using iterator_category = std::random_access_iterator_tag;
        using difference_type   = std::ptrdiff_t;
        using value_type        = T;
        using pointer           = const T*;
        using reference         = const T&;

        /// Singular iterator, as Iterator().
        JIARRAY_HD constexpr ConstIterator() noexcept : m_ptr(nullptr) {
        }

        JIARRAY_HD constexpr explicit ConstIterator(pointer ptr) noexcept : m_ptr(ptr) {
        }

        // Allow implicit conversion from Iterator to ConstIterator; operator-> rather than &*it,
        // which would dereference the null pointer of a singular iterator.
        JIARRAY_HD constexpr ConstIterator(const Iterator& it) noexcept : m_ptr(it.operator->()) {
        }

        // Arithmetic operators
        JIARRAY_HD constexpr ConstIterator operator+(difference_type n) const noexcept {
            return ConstIterator(m_ptr + n);
        }
        JIARRAY_HD constexpr ConstIterator operator-(difference_type n) const noexcept {
            return ConstIterator(m_ptr - n);
        }

        JIARRAY_HD constexpr ConstIterator& operator+=(difference_type n) noexcept {
            m_ptr += n;
            return *this;
        }
        JIARRAY_HD constexpr ConstIterator& operator-=(difference_type n) noexcept {
            m_ptr -= n;
            return *this;
        }

        JIARRAY_HD constexpr reference operator[](difference_type n) const noexcept {
            return *(m_ptr + n);
        }

        JIARRAY_HD constexpr difference_type operator-(const ConstIterator& other) const noexcept {
            return m_ptr - other.m_ptr;
        }

        // Comparison operators
        JIARRAY_HD constexpr bool operator<(const ConstIterator& other) const noexcept {
            return m_ptr < other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator<=(const ConstIterator& other) const noexcept {
            return m_ptr <= other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator>(const ConstIterator& other) const noexcept {
            return m_ptr > other.m_ptr;
        }
        JIARRAY_HD constexpr bool operator>=(const ConstIterator& other) const noexcept {
            return m_ptr >= other.m_ptr;
        }

        // Dereference operators - const만!
        JIARRAY_HD constexpr reference operator*() const noexcept {
            return *m_ptr;
        }
        JIARRAY_HD constexpr pointer operator->() const noexcept {
            return m_ptr;
        }

        // Increment/decrement operators
        JIARRAY_HD constexpr ConstIterator& operator++() noexcept {
            ++m_ptr;
            return *this;
        }
        JIARRAY_HD constexpr ConstIterator operator++(int) noexcept {
            ConstIterator tmp = *this;
            ++(*this);
            return tmp;
        }
        JIARRAY_HD constexpr ConstIterator& operator--() noexcept {
            --m_ptr;
            return *this;
        }
        JIARRAY_HD constexpr ConstIterator operator--(int) noexcept {
            ConstIterator tmp = *this;
            --(*this);
            return tmp;
        }

        // Equality operators
        JIARRAY_HD friend constexpr bool operator==(const ConstIterator& a, const ConstIterator& b) noexcept {
            return a.m_ptr == b.m_ptr;
        }
        JIARRAY_HD friend constexpr bool operator!=(const ConstIterator& a, const ConstIterator& b) noexcept {
            return a.m_ptr != b.m_ptr;
        }

    private:
        pointer m_ptr;
    };

    /// @name Iterator access
    /// @{
    JIARRAY_HD Iterator begin() noexcept {
        return Iterator(mm);
    }
    JIARRAY_HD Iterator end() noexcept {
        return Iterator(mm + nn);
    }
    JIARRAY_HD ConstIterator begin() const noexcept {
        return ConstIterator(mm);
    }
    JIARRAY_HD ConstIterator end() const noexcept {
        return ConstIterator(mm + nn);
    }
    JIARRAY_HD ConstIterator cbegin() const noexcept {
        return ConstIterator(mm);
    }
    JIARRAY_HD ConstIterator cend() const noexcept {
        return ConstIterator(mm + nn);
    }
    /// @}

    // ========================================================================
    // Cereal serialization
    // ========================================================================
#ifdef JIARRAY_CEREAL
public:
    template <class Archive>
    void serialize(Archive& ar) {
        static_assert(!std::is_pointer_v<T>, "JIArray does not support serialization for pointer types");

        if constexpr (Archive::is_loading::value) {
            if (allocated == JIARRAY_ALLOCATED_ALL) {
                destroy();
            }
        }

        // The wire field stays a 32-bit int so archives keep their layout; the 64-bit sum is rebuilt on load.
        int sum_of_offset_wire = static_cast<int>(sumOfOffset);
        ar(nn, rankSize, offset, sum_of_offset_wire, sizes, allocated);
        if constexpr (Archive::is_loading::value) {
            sumOfOffset = 0;
            for (int i = 0; i < RANK; i++) {
                sumOfOffset += static_cast<std::ptrdiff_t>(offset[i]) * rankSize[i];
            }
        }

        if constexpr (Archive::is_saving::value) {
            if (nn == 0) return;
        }

        if constexpr (Archive::is_loading::value) {
            mm = allocateElements(nn);
        }

        if constexpr (std::is_arithmetic_v<T>) {
            ar(cereal::binary_data(mm, nn * sizeof(T)));
        } else {
            for (int i = 0; i < nn; i++) {
                ar(mm[i]);
            }
        }
    }
#endif
};

// ============================================================================
// Type aliases for convenience
// ============================================================================
//
// These are namespaced `using` aliases (not preprocessor macros): they live in
// `dnegri::jiarray`, respect scoping, appear in diagnostics/IDE tooling, and
// cannot clobber unrelated identifiers named e.g. `zint1`. Reach them via
// `using namespace dnegri::jiarray;` or qualification, like any other name here.
// (Prior releases defined these as `#define zint1 JIArray<int,1>` — global,
// unscoped, and collision-prone; replaced in this release.)

/// @name Boolean array type aliases
/// @{
using zbool1 = JIArray<bool, 1>;
using zbool2 = JIArray<bool, 2>;
using zbool3 = JIArray<bool, 3>;
using zbool4 = JIArray<bool, 4>;
using zbool5 = JIArray<bool, 5>;
/// @}

/// @name Integer array type aliases
/// @{
using zint1 = JIArray<int, 1>;
using zint2 = JIArray<int, 2>;
using zint3 = JIArray<int, 3>;
using zint4 = JIArray<int, 4>;
using zint5 = JIArray<int, 5>;
/// @}

/// @name Double-precision floating-point array type aliases
/// @{
using zdouble1 = JIArray<double, 1>;
using zdouble2 = JIArray<double, 2>;
using zdouble3 = JIArray<double, 3>;
using zdouble4 = JIArray<double, 4>;
using zdouble5 = JIArray<double, 5>;
using zdouble6 = JIArray<double, 6>;
/// @}

/// @name Single-precision floating-point array type aliases
/// @{
using zfloat1 = JIArray<float, 1>;
using zfloat2 = JIArray<float, 2>;
using zfloat3 = JIArray<float, 3>;
using zfloat4 = JIArray<float, 4>;
using zfloat5 = JIArray<float, 5>;
/// @}

/// @name String array type aliases
/// @{
using zstring1 = JIArray<std::string, 1>;
using zstring2 = JIArray<std::string, 2>;
using zstring3 = JIArray<std::string, 3>;
using zstring4 = JIArray<std::string, 4>;
using zstring5 = JIArray<std::string, 5>;
/// @}

// ============================================================================
// Loop macros
// ============================================================================

/**
 * @def ffor
 * @brief Flexible for-loop macro that adapts to indexing convention
 * @param i Loop variable
 * @param begin Start index
 * @param end End index (inclusive for 1-based, exclusive for 0-based)
 * @param step Step size (optional, defaults to 1)
 */
// Pick the user-supplied step argument when present, otherwise fall
// back to 1. Uses C++20 __VA_OPT__ so `ffor(i, b, e, 2)` walks i += 2
// and `ffor(i, b, e)` walks i += 1.
//
// The previous position-counting trick — GET_STEP_IMPL(_1,_2,N,...) N
// with GET_STEP(...) = GET_STEP_IMPL(__VA_ARGS__, __VA_ARGS__, 1) —
// silently expanded `GET_STEP(2)` to `GET_STEP_IMPL(2, 2, 1)` and picked
// the third position (= the fallback `1`), so a single user-supplied
// step value was always ignored.
//
// Compiler requirements:
//   - GCC ≥ 10  (default)
//   - Clang ≥ 10 (default)
//   - MSVC ≥ 19.30 (VS 2022) with /Zc:preprocessor or /std:c++20
//     The INTERFACE flag in the project's CMakeLists adds
//     /Zc:preprocessor for every consumer automatically.
#define GET_STEP_IMPL(_1, _2, ...) _2
#define GET_STEP(...)              GET_STEP_IMPL(0 __VA_OPT__(, ) __VA_ARGS__, 1)

// `end` goes through detail::loopBound, so it is one complete expression
// whatever operators it holds (a bare `i <= end` turned `zfor(k, c ? a : b)`
// into `(k <= c) ? a : b`, an endless loop), and a bool bound -- the former
// `zfor(i, n && !found)` break-condition idiom -- no longer compiles. `begin`
// and the step sit in assignment context, where precedence cannot bite.
#if JIARRAY_OFFSET == 0
    #define ffor(i, begin, end, ...)                                                                                  \
        for (int i = begin; i < ::dnegri::jiarray::detail::loopBound(end); i += GET_STEP(__VA_ARGS__))
    #define ffor_back(i, begin, end, ...)                                                                             \
        for (int i = begin; i >= ::dnegri::jiarray::detail::loopBound(end); i -= GET_STEP(__VA_ARGS__))
#else
    #define ffor(i, begin, end, ...)                                                                                  \
        for (int i = begin; i <= ::dnegri::jiarray::detail::loopBound(end); i += GET_STEP(__VA_ARGS__))
    #define ffor_back(i, begin, end, ...)                                                                             \
        for (int i = begin; i >= ::dnegri::jiarray::detail::loopBound(end); i -= GET_STEP(__VA_ARGS__))
#endif

/**
 * @def zfor
 * @brief Loop from offset to end (offset-aware)
 * @param i Loop variable
 * @param end End index
 */
#define zfor(i, end) ffor(i, JIARRAY_OFFSET, end)

/**
 * @brief Generic multidimensional array type alias
 * @tparam Type Element type
 * @tparam N Rank (default: 1)
 */
template <typename Type, int N = 1>
using zarray = JIArray<Type, N, std::make_index_sequence<N>>;

} // namespace dnegri::jiarray
