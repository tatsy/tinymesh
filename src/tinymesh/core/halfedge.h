#ifdef _MSC_VER
#pragma once
#endif

#ifndef TINYMESH_HALFEDGE_H
#define TINYMESH_HALFEDGE_H

#include <memory>
#include <utility>

#include "core/api.h"

namespace tinymesh {

class TINYMESH_API Halfedge {
public:
    Halfedge();
    Halfedge(const Halfedge &he) = default;
    Halfedge(Halfedge &&he) noexcept = default;
    virtual ~Halfedge() = default;

    Halfedge &operator=(const Halfedge &he) = default;
    Halfedge &operator=(Halfedge &&he) noexcept = default;

    bool operator==(const Halfedge &other) const;

    double length() const;
    double cotWeight() const;

    Vertex *src() {
        return src_;
    }
    const Vertex *src() const {
        return src_;
    }
    Vertex *dst() {
        return next_->src_;
    }
    const Vertex *dst() const {
        return next_->src_;
    }
    Halfedge *next() {
        return next_;
    }
    const Halfedge *next() const {
        return next_;
    }
    Halfedge *prev() {
        return const_cast<Halfedge *>(std::as_const(*this).prev());
    }
    const Halfedge *prev() const {
        Halfedge *iter = next_;
        while (iter->next_ != this) {
            iter = iter->next_;
        }
        return iter;
    }

    Halfedge *rev() {
        return rev_;
    }
    const Halfedge *rev() const {
        return rev_;
    }
    Face *face() {
        return face_;
    }
    const Face *face() const {
        return face_;
    }
    int index() const {
        return index_;
    }
    bool isLocked() const;

    bool isBoundary() const {
        return isBoundary_;
    }

    void setIsBoundary(bool flag) {
        isBoundary_ = flag;
    }

private:
    Vertex *src_ = nullptr;
    Halfedge *next_ = nullptr;
    Halfedge *rev_ = nullptr;
    Face *face_ = nullptr;
    int index_ = -1;
    bool isBoundary_ = false;

    friend class Mesh;
};

}  // namespace tinymesh

#endif  // TINYMESH_HALFEDGE_H
