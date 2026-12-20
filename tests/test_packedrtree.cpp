#include <packedrtree.hpp>
#include <cubao/flatbush.h>

#include <cassert>
#include <cstring>
#include <random>

using namespace FlatGeobuf;

static void test_packing(uint16_t fanout)
{
    std::mt19937 rng(127);
    std::vector<NodeItem> boxes;
    for (uint64_t i = 0; i < 2051; ++i) {
        double x = rng() % 128, y = rng() % 128;
        // Offsets can be sparse or repeated. The last box collapses the rest
        // into one global Hilbert cell.
        boxes.push_back({x, y, x + 1, y + 2, (i % 937) * 1000000000ull});
    }
    boxes.push_back({1e10, 1e10, 1e10, 1e10, 17});
    PackedRTree tree(boxes, fanout);
    assert(tree.size() == PackedRTree::size(boxes.size(), fanout));
    auto sorted = boxes;
    hilbertSort(sorted);
    size_t row = 0;
    tree.leaves([&](const NodeItem &b) { assert(b == sorted[row++]); });
    assert(row == boxes.size());

    for (double side : {0., 1., 19., 100., 200., 1e10}) {
        NodeItem q{0, 0, side, side, 0};
        std::vector<SearchResultItem> expected;
        for (size_t j = 0; j < sorted.size(); ++j) {
            const auto &b = sorted[j];
            if (b.minX <= side && b.minY <= side)
                expected.push_back({b.offset, j});
        }
        assert(tree.search(0, 0, side, side) == expected);
        std::vector<uint64_t> ids{123};
        tree.append_matches(q, ids);
        assert(ids.size() == expected.size() + 1 && ids.front() == 123);
        for (size_t j = 0; j < expected.size(); ++j)
            assert(ids[j + 1] == expected[j].offset);
    }
    // Both nearest implementations must break ties by the original offset.
    std::vector<PackedRTree::Hit> reference;
    for (auto b : boxes)
        reference.emplace_back(std::hypot(b.minX, b.minY), b.offset);
    std::sort(reference.begin(), reference.end());
    for (size_t k : {1, 16, 17}) {
        auto hits = tree.nearest(0, 0, k, 100., {});
        assert(hits.size() == k);
        assert(std::equal(hits.begin(), hits.end(), reference.begin()));
    }
}

static void test_stream()
{
    try {
        PackedRTree(nullptr, 1, 2);
        assert(false);
    } catch (const std::invalid_argument &) {
    }
    // The original constructor takes leaves in the caller's chosen order.
    std::vector<NodeItem> items{
        {9, 9, 9, 9, 7}, {1, 2, 2, 3, 7}, {0, 0, 1, 1, 92}};
    PackedRTree tree(items, calcExtent(items), 2);
    std::vector<uint8_t> bytes(1); // unaligned start in a larger message
    tree.streamWrite([&](const uint8_t *p, size_t n) {
        bytes.insert(bytes.end(), p, p + n);
    });
    assert(bytes.size() == 1 + 6 * 40);
    auto load = [&] { return PackedRTree(bytes.data() + 1, items.size(), 2); };
    assert(load().getNodes() == tree.getNodes());

    // Rebuild stale parent bounds, but reject a broken child link.
    double stale = 200;
    std::memcpy(bytes.data() + 1, &stale, sizeof(stale));
    auto restored = load();
    assert(restored.getExtent() == tree.getExtent());
    const std::vector<SearchResultItem> expected{{7, 1}, {92, 2}};
    assert(restored.search(0, 0, 2, 2) == expected);
    uint64_t invalid = 0;
    std::memcpy(bytes.data() + 1 + offsetof(NodeItem, offset), &invalid,
                sizeof(invalid));
    try {
        load();
        assert(false);
    } catch (const std::invalid_argument &) {
    }
}

static void test_item_sort()
{
    std::deque<Item> items;
    std::vector<std::shared_ptr<Item>> pointers;
    for (uint64_t i = 0; i < 129; ++i) {
        double x = i % 5, y = i % 3;
        items.push_back({{x, y, x, y, i}});
        pointers.push_back(std::make_shared<Item>(items.back()));
    }
    hilbertSort(items);
    hilbertSort(pointers);
    PackedRTree tree(pointers, calcExtent(pointers));
    size_t row = 0;
    tree.leaves([&](const NodeItem &b) {
        assert(b == items[row].nodeItem);
        if (row && b.minX == items[row - 1].nodeItem.minX &&
            b.minY == items[row - 1].nodeItem.minY)
            assert(b.offset > items[row - 1].nodeItem.offset);
        ++row;
    });
    assert(row == items.size());
}

static void test_flatbush()
{
    flatbush::FlatBush<double> tree;
    tree.Finish();
    assert(tree.Search(0, 0, 1, 1).empty());
    tree.NodeSize = 3;
    for (int i = 0; i < 257; ++i)
        assert(tree.Add(i + 1, 0, i, 0, 10, i) == i);
    tree.Finish();
    auto snapshot = tree.snapshot();
    tree.Finish();
    assert(snapshot == tree.snapshot());
    assert(tree.box(12)[0] == 13 && tree.label(12)[1] == 12);
    auto ids = tree.Search(12, 0, 12, 0);
    std::sort(ids.begin(), ids.end());
    assert(ids == std::vector<int>({11, 12}));
    assert(tree.Add(12, 0, 12, 0) == 257);
    assert(tree.Search(12, 0, 12, 0).empty());
    tree.Finish();
    assert(tree.Search(12, 0, 12, 0).size() == 3);
    assert(snapshot->search(12, 0, 12, 0).size() == 2);
}

int main()
{
    for (uint16_t size : {2, 9, 11, 12, 16, 33})
        test_packing(size);
    test_stream();
    test_item_sort();
    test_flatbush();
}
