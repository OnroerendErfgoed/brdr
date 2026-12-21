import pytest
import yaml

from brdr.config_schema import aligner_config_from_dict
from brdr.config_schema import aligner_config_from_yaml_file
from brdr.config_schema import aligner_config_to_dict
from brdr.config_schema import describe_aligner_config
from brdr.config_schema import describe_processor_config
from brdr.config_schema import generate_example_config_yaml
from brdr.config_schema import processor_config_from_dict
from brdr.config_schema import processor_config_from_yaml_file
from brdr.config_schema import processor_config_to_dict
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.enums import DiffMetric
from brdr.enums import OpenDomainStrategy


def test_describe_processor_config_covers_every_dataclass_field():
    infos = describe_processor_config()
    field_names = {info.name for info in infos}
    assert field_names == set(ProcessorConfig.__dataclass_fields__)


def test_describe_processor_config_parses_known_field_docs():
    infos = {info.name: info for info in describe_processor_config()}
    od_strategy = infos["od_strategy"]
    assert od_strategy.default is ProcessorConfig().od_strategy
    assert "Open Domain" in od_strategy.description


def test_describe_aligner_config_covers_every_dataclass_field():
    infos = describe_aligner_config()
    field_names = {info.name for info in infos}
    assert field_names == set(AlignerConfig.__dataclass_fields__)


def test_processor_config_from_dict_converts_enum_by_name():
    config = processor_config_from_dict(
        {"od_strategy": "SNAP_INNER_SIDE", "max_outer_buffer": 77}
    )
    defaults = ProcessorConfig()
    assert OpenDomainStrategy.SNAP_INNER_SIDE is not defaults.od_strategy
    assert config.od_strategy is OpenDomainStrategy.SNAP_INNER_SIDE
    assert config.max_outer_buffer == 77
    # Fields not present in the dict keep the dataclass default.
    assert config.snap_strategy is defaults.snap_strategy


def test_processor_config_from_dict_converts_list_to_tuple():
    config = processor_config_from_dict(
        {"network_oneway_forward_values": ["yes", "forward"]}
    )
    assert config.network_oneway_forward_values == ("yes", "forward")


def test_processor_config_roundtrip_through_dict():
    original = ProcessorConfig(od_strategy=OpenDomainStrategy.EXCLUDE)
    data = processor_config_to_dict(original)
    assert data["od_strategy"] == "EXCLUDE"
    restored = processor_config_from_dict(data)
    assert restored == original


def test_aligner_config_roundtrip_through_dict():
    original = AlignerConfig(
        diff_metric=DiffMetric.AREA_CHANGE, correction_distance=0.5
    )
    data = aligner_config_to_dict(original)
    assert data["diff_metric"] == "AREA_CHANGE"
    restored = aligner_config_from_dict(data)
    assert restored == original


def test_generate_example_config_yaml_is_valid_and_complete():
    text = generate_example_config_yaml()
    data = yaml.safe_load(text)
    assert set(data["processor"]) == set(ProcessorConfig.__dataclass_fields__)
    assert set(data["aligner"]) == set(AlignerConfig.__dataclass_fields__)
    # Values round-trip back into real config objects without error.
    assert processor_config_from_dict(data["processor"]) == ProcessorConfig()
    assert aligner_config_from_dict(data["aligner"]) == AlignerConfig()


def test_config_from_yaml_file(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(generate_example_config_yaml(), encoding="utf-8")

    processor_config = processor_config_from_yaml_file(str(config_path))
    aligner_config = aligner_config_from_yaml_file(str(config_path))

    assert processor_config == ProcessorConfig()
    assert aligner_config == AlignerConfig()


def test_config_from_dict_rejects_unknown_fields():
    with pytest.raises(ValueError, match="line_stabilty_tolerance"):
        aligner_config_from_dict({"line_stabilty_tolerance": 1.0})


def test_config_yaml_rejects_unknown_section(tmp_path):
    path = tmp_path / "cfg.yaml"
    path.write_text("aligners:\n  max_workers: 2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="aligners"):
        aligner_config_from_yaml_file(str(path))


def test_describe_config_type_has_no_default():
    for info in describe_processor_config() + describe_aligner_config():
        assert "default" not in info.type, info


def test_open_domain_strategy_json_roundtrip():
    import json

    dumped = json.dumps({"od_strategy": OpenDomainStrategy.SNAP_ALL_SIDE})
    loaded = json.loads(dumped)["od_strategy"]
    assert OpenDomainStrategy(loaded) is OpenDomainStrategy.SNAP_ALL_SIDE
