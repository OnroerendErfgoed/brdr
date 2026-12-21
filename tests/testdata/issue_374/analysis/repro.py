import sys, json
from shapely import wkt, to_geojson
from shapely.geometry import shape, mapping
from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.be.grb.loader import GRBActualLoader
from brdr.be.grb.enums import GRBType
import brdr; print(brdr.__file__)
S = sys.argv[1]
g = wkt.loads(open(S + "/wkt.txt").read())
print(g.geom_type, len(g.geoms), g.area, [p.area for p in g.geoms], [[shape(i).area if False else __import__('shapely').Polygon(i).area for i in p.interiors] for p in g.geoms])
a = Aligner(crs="EPSG:31370")
a.load_thematic_data(DictLoader({"t": g}))
a.load_reference_data(GRBActualLoader(grb_type=GRBType.ADP, aligner=a, partition=1000))
ref = {k: v.geometry for k, v in a.reference_data.features.items()}
print("n ref", len(ref))
json.dump({"type":"FeatureCollection","features":[{"type":"Feature","properties":{"CAPAKEY":str(k)},"geometry":mapping(v)} for k,v in ref.items()]}, open(S+"/adp.geojson","w"))
