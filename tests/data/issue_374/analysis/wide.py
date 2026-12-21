import sys, json
from shapely import wkt, Polygon
from shapely.geometry import shape
from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.constants import *
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
ref = {f["properties"]["CAPAKEY"]: shape(f["geometry"]) for f in json.load(open(S+"/adp.geojson"))["features"]}
a = Aligner(crs="EPSG:31370")
a.load_thematic_data(DictLoader({"t": g}))
a.load_reference_data(DictLoader(ref))
pr = a.process(relevant_distances=[1.0]).results["t"]
r = pr[1.0]["result"]
print(r.geom_type, [round(Polygon(i).area,4) for i in r.interiors])
print("parts touch:", g.geoms[0].distance(g.geoms[1]), g.geoms[0].intersection(g.geoms[1]).geom_type, round(g.geoms[0].intersection(g.geoms[1]).length,2))
rds = [round(k/10,1) for k in range(0,81)]
p = a.predict(relevant_distances=rds).results["t"]
print({float(rd): (float(v["properties"][PREDICTION_SCORE]), round(v["result"].area,2), len(v["result"].interiors) if v["result"].geom_type=="Polygon" else "multi") for rd, v in p.items() if PREDICTION_SCORE in v["properties"]})
pr = a.process(relevant_distances=rds).results["t"]
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresults as gd
print({float(k): v for k, v in gd(pr, g, None).items()})
