# DDG Phase-Field Development Display Protocol v1

## 1. Scope

This protocol defines the development-time connection between the C++ backend
and the frontend display mode. The backend owns simulation startup:

1. A developer starts the backend from the command line with one local input
   JSON file.
2. The backend validates and initializes the solver, then opens a WebSocket
   listener.
3. The frontend enters display mode and connects to the fixed WebSocket URL.
4. The backend streams renderable state after each completed analysis step.
5. The backend continues to persist complete local JSON snapshots.

The frontend does not submit preprocessing data and does not create simulation
tasks during this milestone. HTTP task submission is deliberately deferred.

The canonical wire format is UTF-8 JSON. Node and triangle indices are 0-based.
The v1 solver is a two-dimensional triangular-mesh, quasi-static phase-field
fracture solver.

## 2. Development Startup

The next backend implementation task is a command-line stream adapter that
starts one simulation session:

```bash
./build_backend/simDER \
  tools/testing/generated/legacy-tensile.simulation-input.json \
  --stream \
  --listen 127.0.0.1 \
  --port 8080 \
  --output-dir /tmp/ddg-phase-field-output
```

Development defaults:

| Setting | Default |
| --- | --- |
| WebSocket URL | `ws://127.0.0.1:8080/api/v1/dev/events` |
| Active sessions | One backend process owns one simulation |
| Startup behavior | Wait for the first display client before advancing |
| Reconnect behavior | Send the latest complete state immediately |
| Local snapshots | Continue writing independently of frontend connection |

These flags and the WebSocket listener are specified here as the next adapter
boundary; they are not implemented by the current CLI yet. The fixed endpoint
keeps the first frontend integration small. A future multi-session service may
replace it with session-specific URLs.

## 3. Frontend Display Mode

The frontend display mode connects directly:

```text
WS /api/v1/dev/events
```

If the backend has not started yet, the frontend should retry with a short
delay, for example one second. The frontend does not send WebSocket commands in
v1. Every server text frame contains one JSON object satisfying
[`simulation-stream-event.schema.json`](./simulation-stream-event.schema.json).

On each new WebSocket connection, the backend sends:

1. One `simulation.initialized` event containing topology and the latest known
   renderable state.
2. Future `simulation.step` events as analysis steps complete.
3. Exactly one terminal `simulation.completed` or `simulation.failed` event.

The frontend replaces its local state when receiving `simulation.initialized`.
It ignores any later event whose `sequence` is not greater than the last
applied sequence.

### Initialization event

The first event includes fixed mesh topology:

```json
{
  "schema_version": "1.0",
  "simulation_id": "cli-session",
  "sequence": 0,
  "event_type": "simulation.initialized",
  "state": {
    "schema_version": "1.0",
    "case_id": "minimal-tensile-test",
    "step": 0,
    "time": 0.0,
    "status": "ready",
    "nodes": [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]],
    "triangles": [[0, 1, 2]],
    "phi": [0.0, 0.0, 0.0],
    "failed_elements": [false],
    "reaction_force": {},
    "metrics": {
      "max_element_phi": 0.0,
      "failed_element_count": 0,
      "displacement_iterations": 0,
      "phase_field_iterations": 0
    }
  }
}
```

### Analysis-step event

Later events omit topology. The frontend updates coordinates, nodal phase
field, failed-element styling, and metrics:

```json
{
  "schema_version": "1.0",
  "simulation_id": "cli-session",
  "sequence": 17,
  "event_type": "simulation.step",
  "state": {
    "step": 17,
    "time": 0.017,
    "status": "ready",
    "nodes": [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0017]],
    "phi": [0.0, 0.3, 1.0],
    "failed_elements": [false],
    "reaction_force": {"top-driven": [0.0, 123.4]},
    "metrics": {
      "max_element_phi": 0.4333333333,
      "failed_element_count": 0,
      "displacement_iterations": 3,
      "phase_field_iterations": 2
    }
  }
}
```

## 4. Complete Local State

The backend persists complete self-contained states:

```text
<output-dir>/current-state.json
<output-dir>/snapshots/step_<n>.json
```

These files satisfy
[`simulation-state.schema.json`](./simulation-state.schema.json). They include
topology and remain useful for offline plotting and solver debugging.

The WebSocket stream is intentionally lighter: topology appears in
`simulation.initialized`, while ordinary step events omit it.

## 5. Preprocessing Input

The backend command-line input must satisfy
[`simulation-input.schema.json`](./simulation-input.schema.json). A minimal
fixture is available at
[`examples/tensile-test.simulation-input.json`](./examples/tensile-test.simulation-input.json).

The payload contains:

| Section | Purpose |
| --- | --- |
| `schema_version` | Must be `"1.0"` |
| `case_id` | Stable case name |
| `units` | Explicit unit system; v1 accepts `"SI"` |
| `mesh` | Reference nodes and 0-based triangle connectivity |
| `material` | Elastic and phase-field material parameters |
| `solver` | Time increment and nonlinear solver settings |
| `initial_conditions` | Initial nodal phase field |
| `boundary_conditions` | Displacement and phase-field Dirichlet constraints |
| `loading` | Ordered loading stages |
| `output` | Local snapshot frequency |

The backend validates this file before allocating solver state. It rejects
unsupported versions, non-finite values, invalid indices, repeated triangle
vertices, zero-area triangles, clockwise triangles, and unknown
boundary-condition references.

## 6. SSH Usage

When the backend runs on a remote machine, forward its loopback listener:

```bash
ssh -L 8080:127.0.0.1:8080 user@remote-server
```

The local frontend still connects to:

```text
ws://127.0.0.1:8080/api/v1/dev/events
```

Rendering stays on the local machine. The SSH connection carries structured
state rather than a remote graphical window.

## 7. Deliberately Deferred

The development display milestone does not require:

- `POST /api/v1/simulations`;
- multi-session routing;
- pause, resume, cancel, or manual-step commands;
- authentication or multi-user authorization;
- binary frames or compressed topology;
- HTTP state recovery.

These can be added later without changing the solver API or v1 render state.
