# Shared Frontend/Backend Contract

Start with [`protocol.md`](./protocol.md).

The current milestone is a development display mode:

```text
CLI backend -> fixed WebSocket endpoint -> local frontend renderer
```

The frontend does not submit tasks yet.

## Schemas

- `simulation-input.schema.json`: local preprocessing file read by backend.
- `simulation-state.schema.json`: complete renderable and locally persisted state.
- `simulation-stream-event.schema.json`: realtime WebSocket events.

## Examples

The `examples/` directory contains schema-valid fixtures for local input,
complete state, initialization, analysis-step, completion, and failure.

## Validate fixtures

```bash
python3 shared/validate_examples.py
```

The frontend and backend repositories should both carry this directory without
depending on each other's source tree.
