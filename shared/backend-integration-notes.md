# Backend Integration Notes

## Current Solver Boundary

The C++ solver has already been separated from preprocessing and persistence:

| Concern | Current implementation | Protocol source |
| --- | --- | --- |
| Input parsing | `src/io/SimulationInput` | `simulation-input.schema.json` |
| Domain configuration | `src/model/SimulationConfig` | local preprocessing file |
| One-step execution | `src/solver/world::updateTimeStep()` | internal solver API |
| Run control | `src/control/SimulationController` | development stream adapter |
| Structured state | `src/model/SimulationState` | `simulation-state.schema.json` |
| JSON state serialization | `src/io/SimulationStateJson` | complete local state |
| Local snapshots | `src/io/SimulationOutput` | `current-state.json`, `snapshots/` |

## Minimum Development Stream Adapter

The next backend task is a thin WebSocket adapter around
`SimulationController`:

1. Add CLI flags `--stream`, `--listen`, and `--port`.
2. Open `WS /api/v1/dev/events`.
3. Wait for the first display client before advancing analysis steps.
4. Send one topology-bearing `simulation.initialized` event on each attach.
5. Send a dynamic `simulation.step` event after every completed analysis step.
6. Send one terminal `simulation.completed` or `simulation.failed` event.
7. Keep local snapshot persistence independent from display-client lifetime.

The adapter must not add WebSocket or JSON concerns to `world`.

## Deferred Service Adapter

HTTP submission and multi-session routing are intentionally deferred until the
local frontend display workflow is stable.

## Known Physics Decisions

Before production use, decide whether thickness, gravity, and displacement
damping are intentionally inactive or should be wired into the equations.
