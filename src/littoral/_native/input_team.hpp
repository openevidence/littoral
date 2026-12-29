#pragma once
// A bounded team for one input pass. The calling thread runs record work;
// the remaining participants can also service queued decompression. A batch
// ends as soon as all its record work is done, without waiting for any later
// input blocks already being decoded.
#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

namespace lit {
class InputTeam {
public:
    // One queue node per compressed interval. The producer owns the storage
    // until completion, so enqueue needs no allocator after a read starts.
    struct Read {
        Read* next = nullptr;
        virtual void execute() noexcept = 0;

    protected:
        ~Read() = default;
    };

private:
    std::mutex mutex_;
    std::condition_variable ready_, complete_;
    std::vector<std::thread> threads_;
    Read* first_ = nullptr;
    Read* last_ = nullptr;
    bool stop_ = false;
    std::function<void(size_t)> batch_;
    std::exception_ptr failure_;
    std::vector<size_t> ring_;
    size_t head_ = 0, count_ = 0, active_ = 0, limit_ = 0;

    // Exclude each logical lane while a worker owns its current chunk.
    // A lane may move to another worker but its next chunk cannot overtake it.
    void process(std::unique_lock<std::mutex>& lock) {
        const size_t start = ring_[head_];
        head_ = (head_ + 1) % ring_.size();
        --count_;
        ++active_;
        lock.unlock();
        std::exception_ptr failure;
        try {
            batch_(start);
        } catch (...) {
            failure = std::current_exception();
        }
        lock.lock();
        if (failure && !failure_) {
            failure_ = failure;
            count_ = 0;
        }
        --active_;
        const size_t next = start + chunk * ring_.size();
        if (!failure_ && next < limit_) {
            ring_[(head_ + count_) % ring_.size()] = next;
            ++count_;
            if (count_ == 1) ready_.notify_one();
        }
        if (!count_ && !active_) complete_.notify_one();
    }
    void worker() {
        std::unique_lock<std::mutex> lock(mutex_);
        for (;;) {
            ready_.wait(lock, [&] { return stop_ || first_ || count_; });
            if (first_) {
                auto* item = first_;
                first_ = item->next;
                if (!first_) last_ = nullptr;
                lock.unlock();
                item->execute();
                lock.lock();
            } else if (count_)
                process(lock);
            else
                return;
        }
    }

public:
    static constexpr size_t chunk = 4; // original static OpenMP chunk
    InputTeam() = default;
    InputTeam(const InputTeam&) = delete;
    InputTeam& operator=(const InputTeam&) = delete;
    ~InputTeam() { close(); }
    // Additional participants may start after producers have begun.
    void start(int participants) {
        std::lock_guard<std::mutex> lock(mutex_);
        for (int i = 1; i < participants; ++i) threads_.emplace_back([this] { worker(); });
    }
    void close() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
        }
        ready_.notify_all();
        for (auto& t : threads_)
            if (t.joinable()) t.join();
        std::lock_guard<std::mutex> done(mutex_);
        threads_.clear();
    }
    // A speculative read never blocks its caller when no worker can
    // accept it. An essential read instead runs on its producer then.
    bool offer(Read& job) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (stop_ || threads_.empty()) return false;
        job.next = nullptr;
        if (last_)
            last_->next = &job;
        else
            first_ = &job;
        last_ = &job;
        ready_.notify_one();
        return true;
    }
    void enqueue(Read& job) {
        if (!offer(job)) job.execute();
    }
    // Each call has a single coordinator. Work may throw: drain the active
    // lanes, cancel the remainder and rethrow on that coordinator.
    template <class Fn>
    void run(size_t tiles, size_t lanes, Fn fn) {
        std::unique_lock<std::mutex> lock(mutex_);
        failure_ = nullptr;
        batch_ = std::move(fn);
        limit_ = tiles;
        ring_.resize(lanes);
        head_ = 0;
        count_ = std::min(lanes, (tiles + chunk - 1) / chunk);
        for (size_t k = 0; k < count_; ++k) ring_[k] = k * chunk;
        ready_.notify_all();
        while (count_) process(lock);
        complete_.wait(lock, [&] { return !active_ && !count_; });
        batch_ = {};
        if (failure_) std::rethrow_exception(failure_);
    }
};
} // namespace lit
