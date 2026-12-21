BE_SUPPORTED_CRS = ["EPSG:31370", "EPSG:3812", "EPSG:4258"]
# Default CRS for Belgian/Flemish data sources: Belgian Lambert 2008
BE_DEFAULT_CRS = "EPSG:3812"
# CRS:
# EPSG:31370 – Belge Lambert 72
# EPSG:3812 – Belgian Lambert 2008
# EPSG:4258 – ETRS89 (geografische coördinaten)

# Belgian cadastral parcels (FOD Financiën / SPF Finances, AAPD).
# Single source of truth for the endpoint used by `BeCadastralParcelLoader`.
# The service moved from `ccff02.minfin.fgov.be` (which now redirects here) to
# `eservices.minfin.fgov.be` in 2026 and has been intermittently unreachable
# since (see https://github.com/OnroerendErfgoed/brdr/issues/372). If FOD
# Financiën moves it again, only this constant has to change.
BE_CADASTRAL_BASE_URL = "https://eservices.minfin.fgov.be/geoservices/arcgis"
# ArcGIS REST feature layer with the cadastral parcels (`/query` is appended).
BE_CADASTRAL_ARCGIS_LAYER_URL = (
    f"{BE_CADASTRAL_BASE_URL}/rest/services/WMS/Cadastral_Layers/MapServer/11"
)
# WFS 2.0.0 endpoint with the same parcels (GML only).
BE_CADASTRAL_WFS_URL = (
    f"{BE_CADASTRAL_BASE_URL}/services/WMS/Cadastral_LayersWFS/MapServer/WFSServer?"
)
# Seconds to wait for a connection to the cadastral service before reporting
# it as unavailable. Kept short: when the service is down, connecting is what
# hangs, and the user should hear about it quickly.
BE_CADASTRAL_CONNECT_TIMEOUT = 10
