/**
 * @file beachline.hpp
 * @brief Beach-line structure: balanced AVL BST with linked-list fallback (Spec 04 R6/R10/R13).
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_BEACHLINE_HPP
#define DELAUNAY_FORTUNE_FORTUNE_BEACHLINE_HPP

#include <array>
#include <cstddef>
#include <vector>

#include "fortune/arc.hpp"
#include "geo/point.hpp"

namespace fortune {

/**
 * Sequence of active parabolic arcs ordered left-to-right by dynamic breakpoint position.
 * ArcId handles are stable indices into internal storage and are never invalidated by
 * tree rotations or neighbor removals.
 */
class BeachLine {
  public:
    enum class Mode { BalancedBST, LinkedList };

    explicit BeachLine(const std::vector<geo::Point2>& sites, Mode mode = Mode::BalancedBST);

    bool empty() const { return head_ == -1; }
    void reserve(std::size_t capacity) { nodes_.reserve(capacity); }
    std::size_t size() const { return live_count_; }

    /// Insert the initial single arc when the beach line is empty.
    ArcId insert_initial(int site_index);

    /// Append a new arc to the right of the current rightmost arc (equal topmost-y front).
    ArcId append_right(int site_index);

    /// Locate the live arc vertically above `site` at `sweep_y`.
    ArcId locate_arc_above(const geo::Point2& site, double sweep_y) const;

    /// Split `arc` into (old_left, new_mid, old_right); returns the 3 arc handles.
    std::array<ArcId, 3> split(ArcId arc, int site_index);

    /// Remove `arc` from the beach line (marks dead and bumps its generation).
    void remove(ArcId arc);

    ArcId left(ArcId id) const;
    ArcId right(ArcId id) const;
    ArcId leftmost() const { return head_; }

    bool is_alive(ArcId id) const;
    Arc& arc(ArcId id);
    const Arc& arc(ArcId id) const;

    /// Read-only snapshot of live arcs and their [x_left, x_right] intervals at `sweep_y`.
    std::vector<ArcSnapshot> snapshot(double sweep_y) const;

  private:
    struct Node {
        Arc data;
        bool alive = true;
        // Doubly-linked left-to-right arc order (O(1) neighbor queries).
        ArcId prev = -1;
        ArcId next = -1;
        // AVL tree links (used when mode_ == Mode::BalancedBST).
        ArcId parent = -1;
        ArcId lchild = -1;
        ArcId rchild = -1;
        int height = 1;
    };

    ArcId alloc_node(int site_index);
    int height_of(ArcId id) const;
    void update_height(ArcId id);
    int balance_factor(ArcId id) const;
    ArcId rotate_left(ArcId x);
    ArcId rotate_right(ArcId y);
    void rebalance_up(ArcId id);
    void bst_insert_before(ArcId target, ArcId node);
    void bst_insert_after(ArcId target, ArcId node);
    void bst_erase(ArcId node);
    void replace_in_parent(ArcId u, ArcId v);

    const std::vector<geo::Point2>& sites_;
    Mode mode_;
    std::vector<Node> nodes_;
    ArcId root_ = -1;
    ArcId head_ = -1;
    ArcId tail_ = -1;
    std::size_t live_count_ = 0;
};

}  // namespace fortune

#endif  // DELAUNAY_FORTUNE_FORTUNE_BEACHLINE_HPP
