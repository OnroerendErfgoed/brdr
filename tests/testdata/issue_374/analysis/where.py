import sys, json
from shapely import wkt
from shapely.geometry import shape
from brdr.aligner import Aligner
from brdr.loader import DictLoader
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
ref = {f["properties"]["CAPAKEY"]: shape(f["geometry"]) for f in json.load(open(S+"/adp.geojson"))["features"]}
part = g.geoms[0]
a = Aligner(crs="EPSG:31370")
a.load_thematic_data(DictLoader({"t": part}))
a.load_reference_data(DictLoader(ref))
pr = a.process(relevant_distances=[1.0, 2.0, 3.0]).results["t"]
for rd, r in pr.items():
    for key in ("result_diff_plus", "result_diff_min"):
        d = r[key]
        gs = getattr(d, "geoms", [d])
        big = [x for x in sorted(gs, key=lambda x: -x.area)[:4] if not x.is_empty]
        print(rd, key, round(d.area,2), [(round(x.area,2), [round(c,1) for c in x.centroid.coords[0]]) for x in big])
# Does the thematic part overlap reference / is it in open domain?
from shapely.ops import unary_union
U = unary_union(list(ref.values()))
print("part outside ref", round(part.difference(U).area,2), "ref inside part", round(part.intersection(U).area,2))
for k, v in ref.items():
    i = v.intersection(part).area
    if i > 0.01: print(k, round(v.area,2), round(i,2), round(i/v.area*100,2))
print(pr[1.0]["result_diff_plus"].wkt[:600])
print(pr[3.0]["result_diff_plus"].wkt[:800])
