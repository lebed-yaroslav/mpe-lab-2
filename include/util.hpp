#pragma once
#include <algorithm>
#include <concepts>
#include <memory>
#include <type_traits>


template <class Signature>
struct function_traits;

template <class R, class ...Args>
struct function_traits<R(Args...)> {
    using return_type = R;

    template <class F>
    static constexpr bool matches = 
        std::invocable<F, Args...> and
        std::same_as<std::invoke_result_t<F, Args...>, R>;
};


template <class F, class Signature>
concept Fn = function_traits<Signature>::template matches<F>;

template <class Signature>
struct function_pointer;

template <class R, class ...Args>
struct function_pointer<R(Args...)> {
    using type = R(*)(Args...);
};

template <class Signature>
using FnPtr = function_pointer<Signature>::type;

template <class T>
std::unique_ptr<T[]> make_unique_array(size_t n, const T& value) {
    auto arr = std::make_unique<T[]>(n);
    std::fill_n(arr.get(), n, value);
    return arr;
}
