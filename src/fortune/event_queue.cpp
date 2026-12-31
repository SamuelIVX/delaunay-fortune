/**
 * @file event_queue.cpp
 * @brief Implementation of binary-heap event priority queue (Spec 04 R5).
 */
#include "fortune/event_queue.hpp"

#include <cassert>
#include <utility>

namespace fortune {

bool EventQueue::higher_priority(const Event& a, const Event& b) {
    if (a.point.y > b.point.y) {
        return true;
    }
    if (b.point.y > a.point.y) {
        return false;
    }
    if (a.point.x < b.point.x) {
        return true;
    }
    if (b.point.x < a.point.x) {
        return false;
    }
    if (static_cast<int>(a.kind) != static_cast<int>(b.kind)) {
        return static_cast<int>(a.kind) < static_cast<int>(b.kind);
    }
    return a.id < b.id;
}

EventId EventQueue::push(Event e) {
    const EventId id = next_id_++;
    e.id = id;
    heap_.push_back(e);
    sift_up(heap_.size() - 1);
    return id;
}

Event EventQueue::pop() {
    assert(!heap_.empty() && "EventQueue::pop() called on empty queue");
    Event top = heap_.front();
    if (heap_.size() == 1) {
        heap_.pop_back();
        return top;
    }
    heap_.front() = heap_.back();
    heap_.pop_back();
    sift_down(0);
    return top;
}

void EventQueue::sift_up(std::size_t idx) {
    while (idx > 0) {
        const std::size_t parent = (idx - 1) / 2;
        if (!higher_priority(heap_[idx], heap_[parent])) {
            break;
        }
        std::swap(heap_[idx], heap_[parent]);
        idx = parent;
    }
}

void EventQueue::sift_down(std::size_t idx) {
    const std::size_t n = heap_.size();
    while (true) {
        const std::size_t left = 2 * idx + 1;
        const std::size_t right = 2 * idx + 2;
        std::size_t best = idx;
        if (left < n && higher_priority(heap_[left], heap_[best])) {
            best = left;
        }
        if (right < n && higher_priority(heap_[right], heap_[best])) {
            best = right;
        }
        if (best == idx) {
            break;
        }
        std::swap(heap_[idx], heap_[best]);
        idx = best;
    }
}

}  // namespace fortune
