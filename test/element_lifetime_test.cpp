// element_lifetime_test.cpp
// Elements with a non-trivial destructor are built and destroyed by JIArray
// itself, not by new[]/delete[]: a delete[] of a class with a virtual
// destructor goes through the deleting destructor under the MSVC ABI, which
// LLVM 22 miscompiles into a free of the first element. These tests hold the
// replacement to the semantics new[]/delete[] had.

#include <gtest/gtest.h>
#include <jiarray/JIArray.h>

#include <cstdint>
#include <stdexcept>
#include <string>

using namespace dnegri::jiarray;

namespace {

int num_alive = 0;

struct Polymorphic {
    double value = 7.0;
    Polymorphic() { ++num_alive; }
    Polymorphic(const Polymorphic& other) : value(other.value) { ++num_alive; }
    Polymorphic& operator=(const Polymorphic& other) {
        value = other.value;
        return *this;
    }
    virtual ~Polymorphic() { --num_alive; }
    virtual double get() const { return value; }
};

struct alignas(64) OverAligned {
    double value = 0.0;
    ~OverAligned() {}
};

int num_built     = 0;
int throw_on_call = 0;

struct ThrowsOnBuild {
    ThrowsOnBuild() {
        if (++num_built == throw_on_call) {
            throw std::runtime_error("build");
        }
        ++num_alive;
    }
    ~ThrowsOnBuild() { --num_alive; }
};

int num_class_new    = 0;
int num_class_delete = 0;

// A base that places its objects elsewhere, as one using CUDA managed memory does.
struct ClassAllocated {
    double value = 1.0;
    ClassAllocated() { ++num_alive; }
    virtual ~ClassAllocated() { --num_alive; }
    static void* operator new[](std::size_t bytes) {
        ++num_class_new;
        return ::operator new(bytes);
    }
    static void operator delete[](void* raw) {
        ++num_class_delete;
        ::operator delete(raw);
    }
};

} // namespace

TEST(ElementLifetime, PolymorphicElementsAreBuiltAndDestroyedOnce) {
    num_alive = 0;
    {
        JIArray<Polymorphic, 2> a;
        a.init(3, 4);
        EXPECT_EQ(num_alive, 12);
        EXPECT_DOUBLE_EQ(a(3, 4).get(), 7.0);
    }
    EXPECT_EQ(num_alive, 0);
}

TEST(ElementLifetime, DestroyAndReinitReleaseEveryElement) {
    num_alive = 0;
    JIArray<Polymorphic, 1> a;
    a.init(5);
    a.destroy();
    EXPECT_EQ(num_alive, 0);
    a.init(2);
    EXPECT_EQ(num_alive, 2);
    a.destroy();
    EXPECT_EQ(num_alive, 0);
}

TEST(ElementLifetime, DeepCopyAndMoveOwnTheirElements) {
    num_alive = 0;
    {
        JIArray<Polymorphic, 1> a;
        a.init(4);
        a(2).value = 3.0;

        JIArray<Polymorphic, 1> b;
        b = a;  // deep copy: a second set of four
        EXPECT_EQ(num_alive, 8);
        EXPECT_DOUBLE_EQ(b(2).value, 3.0);

        JIArray<Polymorphic, 1> c(std::move(b));  // ownership moves, nothing is built
        EXPECT_EQ(num_alive, 8);
        EXPECT_DOUBLE_EQ(c(2).value, 3.0);
    }
    EXPECT_EQ(num_alive, 0);
}

TEST(ElementLifetime, NonTrivialElementsKeepTheirAlignment) {
    JIArray<OverAligned, 1> a;
    a.init(3);
    EXPECT_EQ(reinterpret_cast<std::uintptr_t>(a.data()) % alignof(OverAligned), 0u);

    JIArray<std::string, 1> s;
    s.init(2);
    s(1) = "kept";
    EXPECT_EQ(s(1), "kept");
    EXPECT_TRUE(s(2).empty());
}

TEST(ElementLifetime, AThrowingConstructorLeavesNothingAlive) {
    num_alive     = 0;
    num_built     = 0;
    throw_on_call = 3;
    JIArray<ThrowsOnBuild, 1> a;
    EXPECT_THROW(a.init(5), std::runtime_error);
    EXPECT_EQ(num_alive, 0);
}

TEST(ElementLifetime, AClassOwnArrayAllocatorIsStillUsed) {
    num_alive        = 0;
    num_class_new    = 0;
    num_class_delete = 0;
    {
        JIArray<ClassAllocated, 1> a;
        a.init(6);
        EXPECT_EQ(num_class_new, 1);
        EXPECT_EQ(num_alive, 6);
    }
    EXPECT_EQ(num_class_delete, 1);
    EXPECT_EQ(num_alive, 0);
}
