//
// Created by xinjianzhang on 24/03/2026.
//

#ifndef SKBCSV4_VEC_QUEUE_H
#define SKBCSV4_VEC_QUEUE_H

#include <vector>
typedef unsigned int ui;

struct VecQueue {
    std::vector<ui> buf;
    size_t head{0};

    VecQueue() = default;

    explicit VecQueue(size_t capacity) {
        buf.reserve(capacity);
    }

    inline void push(ui val) {
        buf.push_back(val);
    }

    inline ui front() const {
        return buf[head];
    }

    inline void pop() {
        head++;
    }

    inline bool empty() const {
        return head >= buf.size();
    }

    // 消费完一轮后调用，复用已分配内存
    // 调用前必须保证 empty() == true
    inline void reset() {
        buf.clear();
        head = 0;
    }
};

#endif //SKBCSV4_VEC_QUEUE_H
