#ifndef PHARE_CORE_UTILITIES_SCRATCH_HPP
#define PHARE_CORE_UTILITIES_SCRATCH_HPP

#include <algorithm>
#include <cstddef>
#include <new>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace PHARE::core
{
namespace detail
{
    // this thread's free buffers of T; a borrowed buffer lives in its Scratch handle, not here
    template<typename T>
    inline thread_local std::vector<std::vector<T>> free_scratch;
} // namespace detail


// A temporary array of size values of T of unspecified content, borrowed from this thread's free
// buffers and given back by the destructor: a free buffer big enough is reused without allocating,
// otherwise a new one is made. Buffers are never resized, clean_scratch<T>() frees the free ones.
template<typename T>
class Scratch
{
    static_assert(!std::is_same_v<T, bool>, "std::vector<bool> has no data(): use char");

public:
    explicit Scratch(std::size_t const size)
        : buffer_{take_(size)}
        , size_{size}
    {
    }

    ~Scratch()
    {
        try
        {
            detail::free_scratch<T>.push_back(std::move(buffer_));
        }
        catch (std::bad_alloc const&)
        {
            // a destructor must not throw: the buffer is freed instead of kept, which only costs a
            // later allocation
        }
    }

    Scratch(Scratch const&)            = delete;
    Scratch& operator=(Scratch const&) = delete;

    T* data() { return buffer_.data(); }
    std::size_t size() const { return size_; }
    std::span<T> span() { return {buffer_.data(), size_}; }

private:
    // a free buffer whose size() >= size is reused as is (no allocation, no writes); otherwise one
    // free buffer (if any) is dropped, so the list does not fill with small ones, and a new
    // std::vector<T>(size) is made.
    static std::vector<T> take_(std::size_t size);

    std::vector<T> buffer_; // may hold more than size_ values; the handle exposes the first size_
    std::size_t size_;
};


template<typename T>
std::vector<T> Scratch<T>::take_(std::size_t size)
{
    auto& freeList = detail::free_scratch<T>;

    auto bigEnough = std::ranges::find_if(
        freeList, [size](auto const& buffer) { return buffer.size() >= size; });
    if (bigEnough != freeList.end())
    {
        auto buffer = std::move(*bigEnough);
        freeList.erase(bigEnough);
        return buffer;
    }

    if (!freeList.empty()) // too small for this request: dropped so misses do not lengthen the list
        freeList.erase(freeList.begin());

    return std::vector<T>(size);
}


template<typename... Ts>
void clean_scratch() noexcept
{
    (detail::free_scratch<Ts>.clear(), ...);
}

} // namespace PHARE::core

#endif /* PHARE_CORE_UTILITIES_SCRATCH_HPP */
