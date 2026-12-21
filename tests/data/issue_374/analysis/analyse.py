import sys, json
from shapely import wkt
from shapely.geometry import shape
from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.utils.metrics import determine_stability, get_geometry_difference_metrics_from_processresults
from brdr.constants import *
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
ref = {f["properties"]["CAPAKEY"]: shape(f["geometry"]) for f in json.load(open(S+"/adp.geojson"))["features"]}
def run(geom, label):
    a = Aligner(crs="EPSG:31370")
    a.load_thematic_data(DictLoader({"t": geom}))
    a.load_reference_data(DictLoader(ref))
    rds = [round(k/10,1) for k in range(0,31)] + [3.1, 4.0]
    pr = a.process(relevant_distances=rds).results["t"]
    diffs = get_geometry_difference_metrics_from_processresults(pr, geom, None)
    st = determine_stability(rds, list(diffs.values()))
    print("==", label, geom.geom_type, round(geom.area,2))
    for rd in rds:
        r = pr[rd]
        res = r["result"]; rdiff = r["result_diff"]
        nh = sum(len(p.interiors) for p in getattr(res, "geoms", [res])) if res is not None else None
        print(rd, res.geom_type, round(res.area,2), "diff", diffs[rd], "rd_empty", rdiff is None or rdiff.is_empty, "holes", nh, "stab", st.get(rd,{}).get(STABILITY), "zs", st.get(rd,{}).get(ZERO_STREAK), {k:v for k,v in r["properties"].items() if "remark" in k.lower() or "fallback" in k.lower() or "state" in k.lower()})
    p = a.predict().results["t"]
    print("predict:", {rd: (v["properties"].get(PREDICTION_SCORE), v["properties"].get(STABILITY)) for rd, v in p.items() if PREDICTION_SCORE in v["properties"]})
run(g, "merged")
for i, part in enumerate(g.geoms):
    run(part, f"part{i}")
