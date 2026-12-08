"""The lazily built structures of AlignerFeatureCollection are thread-safe."""

import copy
import pickle
import threading
from concurrent.futures import ThreadPoolExecutor

from shapely.geometry import box

import brdr.feature_data as feature_data
from brdr.feature_data import AlignerFeature, AlignerFeatureCollection


def _collection(n=50):
    features = {
        i: AlignerFeature(
            data_id=i, brdr_id=f"id-{i}", geometry=box(i, 0, i + 1, 1), properties={}
        )
        for i in range(n)
    }
    return AlignerFeatureCollection(features=features, is_reference=True)


def test_lazy_structures_built_once_under_concurrency(monkeypatch):
    collection = _collection()
    calls = {"union": 0, "tree": 0}
    barrier = threading.Barrier(8)
    real_union = feature_data.safe_unary_union
    real_tree = feature_data.STRtree

    def slow_union(geoms):
        calls["union"] += 1
        return real_union(geoms)

    def counting_tree(geoms):
        calls["tree"] += 1
        return real_tree(geoms)

    monkeypatch.setattr(feature_data, "safe_unary_union", slow_union)
    monkeypatch.setattr(feature_data, "STRtree", counting_tree)

    def access(_):
        barrier.wait()  # all threads hit the cold properties together
        return collection.union, collection.tree, collection.items

    with ThreadPoolExecutor(max_workers=8) as executor:
        results = list(executor.map(access, range(8)))

    assert calls == {"union": 1, "tree": 1}
    assert all(r[0] is results[0][0] for r in results)
    assert all(r[1] is results[0][1] for r in results)
    assert all(r[2] is results[0][2] for r in results)
    assert results[0][0].area == 50


def test_collection_can_be_pickled_and_copied():
    collection = _collection(5)
    _ = collection.union, collection.items
    for clone in (
        pickle.loads(pickle.dumps(collection)),
        copy.deepcopy(collection),
        copy.copy(collection),
    ):
        assert clone.union.equals(collection.union)
        assert list(clone.items) == list(collection.items)
        assert len(clone.tree.query(box(0, 0, 1, 1))) >= 1
