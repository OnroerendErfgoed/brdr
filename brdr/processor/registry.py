"""
Public face of the processor registry (see `brdr.processor_registry`).

``register_processor`` adds a custom processor next to the built-in ones, so it
is found by `brdr.ops.build_processor`, the CLI ``--processor`` option and the
MCP tools.
"""

from brdr.processor_registry import SHARED_CONFIG_FIELDS
from brdr.processor_registry import ProcessorSpec
from brdr.processor_registry import config_field_owners
from brdr.processor_registry import get_processor_class
from brdr.processor_registry import get_spec
from brdr.processor_registry import get_spec_by_cli_name
from brdr.processor_registry import register_processor
from brdr.processor_registry import registered_specs
from brdr.processor_registry import unregister_processor

__all__ = [
    "SHARED_CONFIG_FIELDS",
    "ProcessorSpec",
    "config_field_owners",
    "get_processor_class",
    "get_spec",
    "get_spec_by_cli_name",
    "register_processor",
    "registered_specs",
    "unregister_processor",
]
