import sys, json
from shapely import wkt
from shapely.geometry import shape
from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.constants import PREDICTION_SCORE
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
ref = {f["properties"]["CAPAKEY"]: shape(f["geometry"]) for f in json.load(open(S+"/adp.geojson"))["features"]}
a = Aligner(crs="EPSG:31370"); a.load_thematic_data(DictLoader({"t": g})); a.load_reference_data(DictLoader(ref))
for mx in (3.0, 3.5, 4.0, 5.0):
    rds=[round(k/10,1) for k in range(0,int(mx*10)+1)]
    p=a.predict(relevant_distances=rds).results["t"]
    print(mx, {float(rd): float(v["properties"][PREDICTION_SCORE]) for rd,v in p.items() if PREDICTION_SCORE in v["properties"]})
r = a.process(relevant_distances=[0.1]).results["t"][0.1]
print("rd0.1 diff area", r["result_diff"].area)
ev = a.evaluate(); print({float(rd): {k: str(v) for k, v in res["properties"].items() if "evaluation" in k or "prediction" in k} for rd, res in ev.results["t"].items()})
