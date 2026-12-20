# headers

Universal headers used by `cubao` team.

## Spatial indexes

The C++17 headers `packedrtree.hpp` and `cubao/flatbush.h` share a packed
Hilbert R-tree. Construct `FlatGeobuf::PackedRTree(nodes)` to pack unsorted
boxes. Passing an explicit extent preserves the supplied leaf order, as do
imports of existing FlatGeobuf trees. Each leaf keeps its original offset.

`flatbush::FlatBush<double>` stores the original segment endpoints and labels
in insertion order. Call `Finish()` after adding segments. Search results
contain insertion IDs in tree traversal order. The pybind11 adapter also
provides `search_batch` for arrays of XY points or bounding boxes.

Run `make test` to compile and exercise the spatial indexes.

## Packaging

Update:

```
# update generate_setup.py version
make clean
make package
make upload
```

---

Related:

-   https://github.com/cubao/3rdparties
