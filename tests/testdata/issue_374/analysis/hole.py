import sys, json
from shapely import wkt, Polygon
from shapely.geometry import shape
from brdr.aligner import Aligner
from brdr.loader import DictLoader
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
ref = {f["properties"]["CAPAKEY"]: shape(f["geometry"]) for f in json.load(open(S+"/adp.geojson"))["features"]}
def proc(geom, rd):
    a = Aligner(crs="EPSG:31370"); a.load_thematic_data(DictLoader({"t": geom})); a.load_reference_data(DictLoader(ref))
    return a.process(relevant_distances=[rd]).results["t"][rd]
r = proc(g, 3.3)["result"]
for i in r.interiors:
    p = Polygon(i); print("hole", round(p.area,4), p.bounds, len(i.coords), "minwidth~", round(p.area/ (p.length/2),5))
p0 = proc(g.geoms[0], 3.3)["result"]; p1 = proc(g.geoms[1], 3.3)["result"]
print("p0 holes", len(p0.interiors), "p1 holes", len(p1.interiors), "gap p0-p1", p0.distance(p1))
from shapely.ops import unary_union
u = unary_union([p0, p1]); print("union holes", [round(Polygon(i).area,4) for i in u.interiors])
# original part0 sliver hole location
print("orig p0 hole bounds", Polygon(g.geoms[0].interiors[0]).bounds)
print("orig union holes", [round(Polygon(i).area,4) for i in unary_union(list(g.geoms)).interiors] if unary_union(list(g.geoms)).geom_type=="Polygon" else unary_union(list(g.geoms)).geom_type)
# which ref does the 109.7 hole match?
h = [Polygon(i) for i in g.geoms[1].interiors][0]
for k,v in ref.items():
    if v.intersection(h).area>1: print("hole~", k, round(v.area,2), round(v.intersection(h).area,2), round(v.symmetric_difference(h).area,3))
for k,v in ref.items():
    i=v.intersection(g.geoms[1]).area
    if i>0.01: print("p1 ref", k, round(v.area,2), round(i,2))
