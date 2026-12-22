import os
from datetime import datetime

from brdr.aligner import Aligner
from brdr.be.grb.grb import (
    summarize_grb_actualisation,
    update_featurecollection_to_actual_grb,
)
from brdr.be.grb.loader import GRBFiscalParcelLoader
from brdr.be.oe.loader import OnroerendErfgoedLoader
from brdr.constants import OBSERVATION_FIELD_NAME
from brdr.utils import write_featurecollection_to_geojson

if __name__ == "__main__":
    """
    # This code shows an example how the aligner can be used inside a flow of
    # parcel change detection:
    # * it can be used to do a first alignment of the original features
    #       (in this case, based on parcel version adpF2022 (1st January 2022)
    # * it can be used to do a new alignment on the actual version of the parcels adp
    # * it can be used to convert the geometries to a observation, to compare and
    #       evaluate if equality is detected after alignement
    """
counter_excluded = 0
# PARAMS
# =========
crs = "EPSG:31370"
limit = 10
bbox = [172800, 170900, 173000, 171100]
bbox = [172000, 172000, 174000, 174000]
base_year = "2022"
# relevant distance that is used to align the original geometries to the
# reference-polygons of the base-year
base_correction = 2
# geometries bigger than this, will be excluded
excluded_area = 10000
# max_distance_for_actualisation  of relevant distance that is used to check if we can auto-align the geometries
# to the actual reference-polygons to get an 'equal' observation
max_distance_for_actualisation = 2
# BASE
# =====
# Initiate an Aligner to create a themeset that is base-referenced on a specific
# base_year
base_aligner = Aligner(crs="EPSG:31370")
print("start loading OE-objects")
# Load the thematic data to evaluate
loader = OnroerendErfgoedLoader(crs="EPSG:31370", bbox=bbox, partition=1000)
# loader = OnroerendErfgoedLoader(objectids= [276,120380])
base_aligner.load_thematic_data(loader)

# Exclude objects bigger than specified area
keys_to_exclude = []
nr_features = len(base_aligner.thematic_data.features)
# for key in base_aligner.base_aligner.thematic_data.features.keys():
#     if base_aligner.base_aligner.base_aligner.thematic_data.features.get(key).geometry.area > excluded_area:
#         keys_to_exclude.append(key)
#         counter_excluded = counter_excluded + 1
#         print("geometrie excluded; bigger than " + str(excluded_area) + ": " + str(key))
# for x in keys_to_exclude:
#     del base_aligner.dict_thematic[x]

print(
    "Number of OE-thematic features loaded into base-aligner: "
    + str(len(base_aligner.thematic_data.features))
)
base_aligner.load_reference_data(
    GRBFiscalParcelLoader(year=base_year, aligner=base_aligner, partition=1000)
)
print("Reference-data loaded")


# # Align the features to the base-GRB
print("Process base objects")
starttime = datetime.now()
base_process_result = base_aligner.process(relevant_distances=[base_correction])
# get resulting aligned features on Adpfxxxx, with observation
processresults = base_process_result.to_geojson(
    aligner=base_aligner, include_metadata=True
)
if not processresults["features"]:
    print("empty processresults")
    exit()
featurecollection_base_result = processresults

# Update Featurecollection to actual version
starttime = datetime.now()
print(starttime)
print("Actualise base objects")
fcs = update_featurecollection_to_actual_grb(
    featurecollection_base_result,
    # base_aligner.name_thematic_id,
    base_metadata_field=OBSERVATION_FIELD_NAME,
    max_distance_for_actualisation=max_distance_for_actualisation,
    crs="EPSG:31370",
)

write_featurecollection_to_geojson(
    os.path.join("output/", "parcel_change_detector_with.geojson"), fcs["result"]
)

stats = summarize_grb_actualisation(fcs)
print(
    "Features: "
    + str(nr_features)
    + "//In result: "
    + str(stats["input_count"])
    + "//Not affected by GRB changes: "
    + str(stats["not_affected"])
    + "//Affected, no change: "
    + str(stats["affected_unchanged"])
    + "//Affected, evaluated: "
    + str(stats["affected_evaluated"])
    + "//Excluded: "
    + str(counter_excluded)
)
print("Features per evaluation: " + str(stats["input_evaluations"]))
endtime = datetime.now()
seconds = (endtime - starttime).total_seconds()
print(endtime)
print("duration of actualisation: " + str(seconds))
