#!/usr/bin/env python3
"""Validate all shared protocol fixtures against their JSON Schemas."""

from __future__ import annotations

import json
from pathlib import Path

from jsonschema import Draft202012Validator
from referencing import Registry, Resource


SHARED = Path(__file__).resolve().parent


def load(filename: str) -> dict:
    return json.loads((SHARED / filename).read_text())


def main() -> None:
    schemas = {
        name: load(name)
        for name in [
            "simulation-input.schema.json",
            "simulation-state.schema.json",
            "simulation-stream-event.schema.json",
        ]
    }
    registry = Registry()
    for schema in schemas.values():
        Draft202012Validator.check_schema(schema)
        registry = registry.with_resource(schema["$id"], Resource.from_contents(schema))

    fixtures = {
        "examples/tensile-test.simulation-input.json": "simulation-input.schema.json",
        "examples/simulation-state.json": "simulation-state.schema.json",
        "examples/simulation.initialized.event.json": "simulation-stream-event.schema.json",
        "examples/simulation.step.event.json": "simulation-stream-event.schema.json",
        "examples/simulation.completed.event.json": "simulation-stream-event.schema.json",
        "examples/simulation.failed.event.json": "simulation-stream-event.schema.json",
    }
    for fixture, schema_name in fixtures.items():
        Draft202012Validator(schemas[schema_name], registry=registry).validate(load(fixture))
        print(f"passed: {fixture}")


if __name__ == "__main__":
    main()
