"""ExtentReferenceLoader: the shared flow of the reference loaders that
download the features around the thematic data of an aligner."""

import pytest
from shapely import box
from shapely.geometry import mapping

from brdr.aligner import Aligner
from brdr.be.be import BeAdministrativeBoundaryLoader
from brdr.be.be import BeCadastralParcelLoader
from brdr.be.grb.enums import GRBType
from brdr.be.grb.loader import GRBActualLoader
from brdr.be.grb.loader import GRBFiscalParcelLoader
from brdr.loader import DictLoader
from brdr.loader import ExtentReferenceLoader
from brdr.loader import OGCFeatureAPIReferenceLoader
from brdr.loader import WFSReferenceLoader
from brdr.nl.loader import BRKLoader


class _BoxLoader(ExtentReferenceLoader):
    """Returns one reference feature: the search area it was given."""

    reference_buffer = 5

    def _download(self, search_area):
        self.seen = search_area
        return {
            "type": "FeatureCollection",
            "features": [
                {
                    "type": "Feature",
                    "properties": {"id": "r"},
                    "geometry": mapping(search_area),
                }
            ],
        }


def _aligner(with_thematic=True):
    aligner = Aligner(crs="EPSG:31370")
    if with_thematic:
        aligner.load_thematic_data(DictLoader({"t": box(0, 0, 10, 10)}))
    return aligner


def test_subclass_only_implements_download():
    aligner = _aligner()
    loader = _BoxLoader(aligner, id_property="id")
    aligner.load_reference_data(loader)
    assert loader.seen.bounds == pytest.approx((-5, -5, 15, 15))
    assert list(aligner.reference_data.features) == ["r"]


def test_without_thematic_data_nothing_is_downloaded():
    loader = _BoxLoader(_aligner(with_thematic=False), id_property="id")
    with pytest.raises(ValueError, match="load thematic data first"):
        loader.load_data()
    assert not hasattr(loader, "seen")


def test_partition_alias():
    loader = _BoxLoader(_aligner(), partition=250)
    assert loader.part == loader.partition == 250
    loader.partition = 0
    assert loader.part == 0


def test_missing_download_is_reported():
    class Incomplete(ExtentReferenceLoader):
        pass

    with pytest.raises(NotImplementedError, match="Incomplete must implement"):
        Incomplete(_aligner()).load_data()


@pytest.mark.parametrize(
    "loader_class",
    [
        GRBActualLoader,
        GRBFiscalParcelLoader,
        OGCFeatureAPIReferenceLoader,
        WFSReferenceLoader,
        BRKLoader,
        BeCadastralParcelLoader,
        BeAdministrativeBoundaryLoader,
    ],
)
def test_extent_loaders_share_the_base(loader_class):
    assert issubclass(loader_class, ExtentReferenceLoader)
    assert "load_data" not in vars(loader_class) or loader_class is GRBActualLoader
    assert "_download" in vars(loader_class)


def test_grb_loader_keeps_its_attributes():
    loader = GRBActualLoader(GRBType.ADP, _aligner(), partition=500)
    assert (loader.part, loader.grb_type, loader.is_reference) == (
        500,
        GRBType.ADP,
        False,
    )
