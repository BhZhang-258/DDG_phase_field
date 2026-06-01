# Backend Simulation Architecture

The backend is split into four layers so solver development does not depend on
transport or persistence details.

## Input

- `src/io/SimulationInput` parses and validates the UTF-8 JSON preprocessing
  payload.
- `src/model/SimulationConfig` is the validated domain configuration consumed by the
  solver.
- JSON parsing is isolated in `src/io/SimulationInput.cpp`.

## Simulation

- `src/solver/world` owns the numerical model, force objects, and linear steppers.
- `world::setPlateStepper()` initializes the model.
- `world::updateTimeStep()` advances exactly one analysis step.
- `world::currentState()` exports a structured `SimulationState`.
- `world` does not parse JSON, write files, or manage a run loop.

## Control

- `src/control/SimulationController` owns one `world` instance.
- It initializes the solver, advances one or more steps, applies the stopping
  condition, and keeps the latest serialized state available for a future HTTP
  or WebSocket adapter.

## Output

- `src/io/SimulationStateJson` serializes a structured state for frontend delivery.
- `src/io/SimulationOutput` atomically refreshes `current-state.json`.
- It stores immutable snapshots according to `output.snapshot_frequency`.
- The initial and completed states are always persisted.
- CLI diagnostics are written to stderr. Frontend state stays in controller
  memory and JSON files, so terminal logging cannot corrupt the transport data.

The CLI in `src/app/main.cpp` is a thin adapter that wires these layers
together. Retired text-option preprocessing code is kept under `legacy/` and is
not part of the backend executable.
