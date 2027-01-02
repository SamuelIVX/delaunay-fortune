/**
 * @file event_queue.hpp
 * @brief Binary-heap event priority queue ordered by y desc, x asc, kind, id (Spec 04 R5).
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_EVENT_QUEUE_HPP
#define DELAUNAY_FORTUNE_FORTUNE_EVENT_QUEUE_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include "fortune/arc.hpp"
#include "geo/point.hpp"

namespace fortune {

struct Event {
    enum class Kind { Site = 0, Circle = 1 } kind = Kind::Site;
    geo::Point2 point;  // Site: site position; Circle: lowest point (cx, cy - r).
    int site_index = -1;
    ArcId arc = -1;                    // Circle: arc to remove.
    geo::Point2 center;                // Circle: Voronoi vertex (cx, cy).
    std::uint64_t arc_generation = 0;  // Lazy-invalidation handle (Spec 05).
    EventId id = -1;                   // Assigned monotonically by EventQueue::push.
};

/// Max-heap on y, min-heap on (x, kind, id) for a strict reproducible total order.
class EventQueue {
  public:
    EventId push(Event e);
    void reserve(std::size_t capacity) { heap_.reserve(capacity); }
    bool empty() const { return heap_.empty(); }
    Event pop();
    std::size_t size() const { return heap_.size(); }

  private:
    static bool higher_priority(const Event& a, const Event& b);
    void sift_up(std::size_t idx);
    void sift_down(std::size_t idx);

    std::vector<Event> heap_;
    EventId next_id_ = 0;
};

}  // namespace fortune

#endif  // DELAUNAY_FORTUNE_FORTUNE_EVENT_QUEUE_HPP
