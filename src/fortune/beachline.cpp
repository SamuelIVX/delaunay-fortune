/**
 * @file beachline.cpp
 * @brief Implementation of AVL balanced BST and linked-list beach line (Spec 04).
 */
#include "fortune/beachline.hpp"

#include <algorithm>
#include <cassert>
#include <limits>

#include "fortune/breakpoint.hpp"

namespace fortune {

BeachLine::BeachLine(const std::vector<geo::Point2>& sites, Mode mode)
    : sites_(sites), mode_(mode) {}

ArcId BeachLine::alloc_node(int site_index) {
    const ArcId id = static_cast<ArcId>(nodes_.size());
    Node n;
    n.data.site_index = site_index;
    n.alive = true;
    n.height = 1;
    nodes_.push_back(n);
    return id;
}

int BeachLine::height_of(ArcId id) const {
    return id == -1 ? 0 : nodes_[static_cast<std::size_t>(id)].height;
}

void BeachLine::update_height(ArcId id) {
    Node& n = nodes_[static_cast<std::size_t>(id)];
    n.height = 1 + std::max(height_of(n.lchild), height_of(n.rchild));
}

int BeachLine::balance_factor(ArcId id) const {
    const Node& n = nodes_[static_cast<std::size_t>(id)];
    return height_of(n.lchild) - height_of(n.rchild);
}

void BeachLine::replace_in_parent(ArcId u, ArcId v) {
    const ArcId p = nodes_[static_cast<std::size_t>(u)].parent;
    if (p == -1) {
        root_ = v;
    } else if (nodes_[static_cast<std::size_t>(p)].lchild == u) {
        nodes_[static_cast<std::size_t>(p)].lchild = v;
    } else {
        nodes_[static_cast<std::size_t>(p)].rchild = v;
    }
    if (v != -1) {
        nodes_[static_cast<std::size_t>(v)].parent = p;
    }
}

ArcId BeachLine::rotate_left(ArcId x) {
    const ArcId y = nodes_[static_cast<std::size_t>(x)].rchild;
    const ArcId b = nodes_[static_cast<std::size_t>(y)].lchild;
    replace_in_parent(x, y);
    nodes_[static_cast<std::size_t>(y)].lchild = x;
    nodes_[static_cast<std::size_t>(x)].parent = y;
    nodes_[static_cast<std::size_t>(x)].rchild = b;
    if (b != -1) {
        nodes_[static_cast<std::size_t>(b)].parent = x;
    }
    update_height(x);
    update_height(y);
    return y;
}

ArcId BeachLine::rotate_right(ArcId y) {
    const ArcId x = nodes_[static_cast<std::size_t>(y)].lchild;
    const ArcId b = nodes_[static_cast<std::size_t>(x)].rchild;
    replace_in_parent(y, x);
    nodes_[static_cast<std::size_t>(x)].rchild = y;
    nodes_[static_cast<std::size_t>(y)].parent = x;
    nodes_[static_cast<std::size_t>(y)].lchild = b;
    if (b != -1) {
        nodes_[static_cast<std::size_t>(b)].parent = y;
    }
    update_height(y);
    update_height(x);
    return x;
}

void BeachLine::rebalance_up(ArcId id) {
    ArcId cur = id;
    while (cur != -1) {
        update_height(cur);
        const int bf = balance_factor(cur);
        if (bf > 1) {
            const ArcId l = nodes_[static_cast<std::size_t>(cur)].lchild;
            if (balance_factor(l) < 0) {
                rotate_left(l);
            }
            cur = rotate_right(cur);
        } else if (bf < -1) {
            const ArcId r = nodes_[static_cast<std::size_t>(cur)].rchild;
            if (balance_factor(r) > 0) {
                rotate_right(r);
            }
            cur = rotate_left(cur);
        }
        cur = nodes_[static_cast<std::size_t>(cur)].parent;
    }
}

void BeachLine::bst_insert_before(ArcId target, ArcId node) {
    if (nodes_[static_cast<std::size_t>(target)].lchild == -1) {
        nodes_[static_cast<std::size_t>(target)].lchild = node;
        nodes_[static_cast<std::size_t>(node)].parent = target;
    } else {
        ArcId cur = nodes_[static_cast<std::size_t>(target)].lchild;
        while (nodes_[static_cast<std::size_t>(cur)].rchild != -1) {
            cur = nodes_[static_cast<std::size_t>(cur)].rchild;
        }
        nodes_[static_cast<std::size_t>(cur)].rchild = node;
        nodes_[static_cast<std::size_t>(node)].parent = cur;
    }
    rebalance_up(nodes_[static_cast<std::size_t>(node)].parent);
}

void BeachLine::bst_insert_after(ArcId target, ArcId node) {
    if (nodes_[static_cast<std::size_t>(target)].rchild == -1) {
        nodes_[static_cast<std::size_t>(target)].rchild = node;
        nodes_[static_cast<std::size_t>(node)].parent = target;
    } else {
        ArcId cur = nodes_[static_cast<std::size_t>(target)].rchild;
        while (nodes_[static_cast<std::size_t>(cur)].lchild != -1) {
            cur = nodes_[static_cast<std::size_t>(cur)].lchild;
        }
        nodes_[static_cast<std::size_t>(cur)].lchild = node;
        nodes_[static_cast<std::size_t>(node)].parent = cur;
    }
    rebalance_up(nodes_[static_cast<std::size_t>(node)].parent);
}

void BeachLine::bst_erase(ArcId z) {
    Node& zn = nodes_[static_cast<std::size_t>(z)];
    ArcId rebal_start = -1;
    if (zn.lchild == -1) {
        rebal_start = zn.parent;
        replace_in_parent(z, zn.rchild);
    } else if (zn.rchild == -1) {
        rebal_start = zn.parent;
        replace_in_parent(z, zn.lchild);
    } else {
        // In-order successor is the leftmost node of right subtree (zn.next).
        ArcId y = zn.rchild;
        while (nodes_[static_cast<std::size_t>(y)].lchild != -1) {
            y = nodes_[static_cast<std::size_t>(y)].lchild;
        }
        const ArcId y_parent = nodes_[static_cast<std::size_t>(y)].parent;
        const ArcId y_right = nodes_[static_cast<std::size_t>(y)].rchild;
        if (y_parent != z) {
            replace_in_parent(y, y_right);
            nodes_[static_cast<std::size_t>(y)].rchild = nodes_[static_cast<std::size_t>(z)].rchild;
            nodes_[static_cast<std::size_t>(nodes_[static_cast<std::size_t>(y)].rchild)].parent = y;
            rebal_start = y_parent;
        } else {
            rebal_start = y;
        }
        replace_in_parent(z, y);
        nodes_[static_cast<std::size_t>(y)].lchild = nodes_[static_cast<std::size_t>(z)].lchild;
        nodes_[static_cast<std::size_t>(nodes_[static_cast<std::size_t>(y)].lchild)].parent = y;
        update_height(y);
    }
    nodes_[static_cast<std::size_t>(z)].parent = -1;
    nodes_[static_cast<std::size_t>(z)].lchild = -1;
    nodes_[static_cast<std::size_t>(z)].rchild = -1;
    if (rebal_start != -1) {
        rebalance_up(rebal_start);
    }
}

ArcId BeachLine::insert_initial(int site_index) {
    assert(empty());
    const ArcId id = alloc_node(site_index);
    head_ = id;
    tail_ = id;
    root_ = id;
    live_count_ = 1;
    return id;
}

ArcId BeachLine::append_right(int site_index) {
    if (empty()) {
        return insert_initial(site_index);
    }
    const ArcId old_tail = tail_;
    const ArcId id = alloc_node(site_index);
    nodes_[static_cast<std::size_t>(old_tail)].next = id;
    nodes_[static_cast<std::size_t>(id)].prev = old_tail;
    tail_ = id;
    if (mode_ == Mode::BalancedBST) {
        bst_insert_after(old_tail, id);
    }
    ++live_count_;
    return id;
}

ArcId BeachLine::locate_arc_above(const geo::Point2& site, double sweep_y) const {
    assert(!empty());
    if (mode_ == Mode::LinkedList) {
        ArcId cur = head_;
        while (cur != -1) {
            const ArcId nxt = nodes_[static_cast<std::size_t>(cur)].next;
            if (nxt == -1) {
                return cur;
            }
            const auto& fl = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(cur)].data.site_index)];
            const auto& fr = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(nxt)].data.site_index)];
            const double xr = breakpoint::x_of(fl, fr, sweep_y);
            if (site.x <= xr) {
                return cur;
            }
            cur = nxt;
        }
        return tail_;
    }

    ArcId cur = root_;
    while (cur != -1) {
        const Node& n = nodes_[static_cast<std::size_t>(cur)];
        const auto& fc = sites_[static_cast<std::size_t>(n.data.site_index)];
        double xl = -std::numeric_limits<double>::infinity();
        double xr = std::numeric_limits<double>::infinity();
        if (n.prev != -1) {
            const auto& fl = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(n.prev)].data.site_index)];
            xl = breakpoint::x_of(fl, fc, sweep_y);
        }
        if (n.next != -1) {
            const auto& fr = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(n.next)].data.site_index)];
            xr = breakpoint::x_of(fc, fr, sweep_y);
        }
        if (site.x < xl && n.lchild != -1) {
            cur = n.lchild;
        } else if (site.x > xr && n.rchild != -1) {
            cur = n.rchild;
        } else {
            return cur;
        }
    }
    return tail_;
}

std::array<ArcId, 3> BeachLine::split(ArcId arc_id, int site_index) {
    assert(is_alive(arc_id));
    const int old_site = nodes_[static_cast<std::size_t>(arc_id)].data.site_index;
    const ArcId prev_id = nodes_[static_cast<std::size_t>(arc_id)].prev;
    const ArcId next_id = nodes_[static_cast<std::size_t>(arc_id)].next;

    // Reuse `arc_id` as the left copy to avoid unnecessary removal; allocate mid & right.
    const ArcId mid = alloc_node(site_index);
    const ArcId right_copy = alloc_node(old_site);

    // Preserve old right edge on right_copy; caller wires new edges between left/mid and mid/right.
    nodes_[static_cast<std::size_t>(right_copy)].data.right_edge =
        nodes_[static_cast<std::size_t>(arc_id)].data.right_edge;
    nodes_[static_cast<std::size_t>(arc_id)].data.right_edge = -1;
    nodes_[static_cast<std::size_t>(arc_id)].data.pending_circle = -1;
    ++nodes_[static_cast<std::size_t>(arc_id)].data.generation;

    // Splice doubly-linked list: prev_id <-> arc_id <-> mid <-> right_copy <-> next_id.
    nodes_[static_cast<std::size_t>(arc_id)].prev = prev_id;
    nodes_[static_cast<std::size_t>(arc_id)].next = mid;
    nodes_[static_cast<std::size_t>(mid)].prev = arc_id;
    nodes_[static_cast<std::size_t>(mid)].next = right_copy;
    nodes_[static_cast<std::size_t>(right_copy)].prev = mid;
    nodes_[static_cast<std::size_t>(right_copy)].next = next_id;
    if (next_id != -1) {
        nodes_[static_cast<std::size_t>(next_id)].prev = right_copy;
    } else {
        tail_ = right_copy;
    }

    if (mode_ == Mode::BalancedBST) {
        bst_insert_after(arc_id, right_copy);
        bst_insert_before(right_copy, mid);
    }
    live_count_ += 2;
    return {arc_id, mid, right_copy};
}

void BeachLine::remove(ArcId arc_id) {
    assert(is_alive(arc_id));
    Node& n = nodes_[static_cast<std::size_t>(arc_id)];
    const ArcId p = n.prev;
    const ArcId nxt = n.next;
    n.alive = false;
    ++n.data.generation;
    n.data.pending_circle = -1;

    if (p != -1) {
        nodes_[static_cast<std::size_t>(p)].next = nxt;
    } else {
        head_ = nxt;
    }
    if (nxt != -1) {
        nodes_[static_cast<std::size_t>(nxt)].prev = p;
    } else {
        tail_ = p;
    }

    if (mode_ == Mode::BalancedBST) {
        bst_erase(arc_id);
    }
    --live_count_;
}

ArcId BeachLine::left(ArcId id) const {
    if (!is_alive(id)) {
        return -1;
    }
    return nodes_[static_cast<std::size_t>(id)].prev;
}

ArcId BeachLine::right(ArcId id) const {
    if (!is_alive(id)) {
        return -1;
    }
    return nodes_[static_cast<std::size_t>(id)].next;
}

bool BeachLine::is_alive(ArcId id) const {
    return id >= 0 && id < static_cast<ArcId>(nodes_.size()) &&
           nodes_[static_cast<std::size_t>(id)].alive;
}

Arc& BeachLine::arc(ArcId id) {
    assert(id >= 0 && id < static_cast<ArcId>(nodes_.size()));
    return nodes_[static_cast<std::size_t>(id)].data;
}

const Arc& BeachLine::arc(ArcId id) const {
    assert(id >= 0 && id < static_cast<ArcId>(nodes_.size()));
    return nodes_[static_cast<std::size_t>(id)].data;
}

std::vector<ArcSnapshot> BeachLine::snapshot(double sweep_y) const {
    std::vector<ArcSnapshot> out;
    out.reserve(live_count_);
    ArcId cur = head_;
    while (cur != -1) {
        const Node& n = nodes_[static_cast<std::size_t>(cur)];
        const auto& fc = sites_[static_cast<std::size_t>(n.data.site_index)];
        double xl = -std::numeric_limits<double>::infinity();
        double xr = std::numeric_limits<double>::infinity();
        if (n.prev != -1) {
            const auto& fl = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(n.prev)].data.site_index)];
            xl = breakpoint::x_of(fl, fc, sweep_y);
        }
        if (n.next != -1) {
            const auto& fr = sites_[static_cast<std::size_t>(
                nodes_[static_cast<std::size_t>(n.next)].data.site_index)];
            xr = breakpoint::x_of(fc, fr, sweep_y);
        }
        out.push_back(ArcSnapshot{fc, xl, xr});
        cur = n.next;
    }
    return out;
}

}  // namespace fortune
