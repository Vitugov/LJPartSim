# JSON Configuration & Save/Load System

## Overview

Externalize substance definitions (atoms, molecules) from hardcoded C# into a JSON file owned by Sim.dll. Implement a save/load system that leverages the existing domain caching infrastructure.

Version: 1 (draft)

---

## Architecture

### Components

```
substances.json                     Sim.dll
(text file, edited manually)        (single owner of the format)
                                    ────────────────────────────
        │                           Reads & parses substances.json
        │                           Validates against engine limits
        └────────────────────────→  Stores substance data in memory
                                    Provides data to clients via API
                                    Writes substances.json + settings.json to cache
                                    Simulation engine
                                    Save/Load
                                         ↑
                                         │
                                    Client (Unity / SimTests)
                                    ────────────────────────
                                    Calls LoadSubstances → gets data via API
                                    Displays substance info in UI
                                    Passes scenario parameters via SimSettings struct
                                    Reads/writes own client settings (camera, display)
```

### Data Ownership

| Data | Owner | Format |
|------|-------|--------|
| Atom/molecule definitions (sigma, epsilon, mass, geometry) | Sim.dll | substances.json |
| Atom/molecule visual properties (colors, sizes) | Client | substances.json (Sim.dll passes through) |
| Scenario parameters (gravity, world generation) | Sim.dll | SimSettings struct (P/Invoke) → settings.json in cache |
| Client settings (camera position, display mode) | Client | Client-managed file in save folder |
| World state (particle positions, velocities) | Sim.dll | .spp files (existing LZ4 format) |

### Data Flow

**New Simulation:**
```
1. Client calls SimAPI_LoadSubstances("substances.json")
   → Sim.dll parses, validates, stores in memory
   → Sim.dll copies substances.json to cache folder

2. Client calls SimAPI_GetSubstancesJson(buf, size)
   → Sim.dll returns substance data as JSON string
   → Client builds UI from this data

3. Client calls SimAPI_Initialize(SimSettings)
   → Sim.dll takes substances from loaded catalog
   → Sim.dll takes parameters from SimSettings struct
   → Sim.dll writes settings.json to cache folder
   → Simulation starts
```

**Load Saved Simulation:**
```
1. Client calls SimAPI_Load("saves/my_save/")
   → Sim.dll copies save folder → cache
   → Sim.dll reads substances.json from cache
   → Sim.dll reads settings.json from cache
   → Simulation initializes, domains load from cache on demand

2. Client reads its own settings file from save folder
   → Restores camera position, display mode, etc.
```

---

## File Formats

### substances.json

```json
{
  "version": 1,
  "atoms": [
    {
      "name": "CH4",
      "sigma": 3.730,
      "epsilon": 3.22,
      "color": "FF8800",
      "size": 3.730
    },
    {
      "name": "CH3",
      "sigma": 3.750,
      "epsilon": 2.13,
      "color": "4488FF",
      "size": 3.750
    },
    {
      "name": "CH2",
      "sigma": 3.950,
      "epsilon": 1.00,
      "color": "44FFFF",
      "size": 3.950
    },
    {
      "name": "Water",
      "sigma": 3.000,
      "epsilon": 1.00,
      "color": "FFB24D",
      "size": 3.000
    },
    {
      "name": "Solid",
      "sigma": 2.556,
      "epsilon": 10000.00,
      "color": "3399FF",
      "size": 2.556
    }
  ],
  "molecules": [
    {
      "name": "Ethane",
      "mass": 30.048,
      "momentOfInertia": 17.82,
      "color": "4488FF",
      "size": 5.29,
      "sites": [
        { "atom": "CH3", "x": -0.77, "y": 0.0 },
        { "atom": "CH3", "x":  0.77, "y": 0.0 }
      ]
    },
    {
      "name": "Propane",
      "mass": 44.064,
      "momentOfInertia": 56.88,
      "color": "44FF88",
      "size": 6.389,
      "sites": [
        { "atom": "CH2", "x":  0.0000, "y":  0.5722 },
        { "atom": "CH3", "x": -1.2921, "y": -0.2668 },
        { "atom": "CH3", "x":  1.2921, "y": -0.2668 }
      ]
    },
    {
      "name": "Methane",
      "mass": 16.032,
      "momentOfInertia": 0.0,
      "color": "44FFFF",
      "size": 3.730,
      "sites": [
        { "atom": "CH4", "x": 0.0, "y": 0.0 }
      ]
    },
    {
      "name": "Water",
      "mass": 1.0,
      "momentOfInertia": 0.0,
      "color": "FFB24D",
      "size": 3.0,
      "sites": [
        { "atom": "Water", "x": 0.0, "y": 0.0 }
      ]
    },
    {
      "name": "Solid",
      "mass": 1000.0,
      "momentOfInertia": 0.0,
      "color": "3399FF",
      "size": 2.556,
      "sites": [
        { "atom": "Solid", "x": 0.0, "y": 0.0 }
      ]
    }
  ]
}
```

Atom order in the array determines atom type index (0-based).
Molecule order in the array determines molecule type index (0-based).
Molecule sites reference atoms by name (must match an atom in the same file).

Visual properties (color, size) are passed through by Sim.dll for client use.
Sim.dll only uses physics properties (sigma, epsilon, mass, momentOfInertia, site geometry).

### settings.json (written by Sim.dll to cache at Initialize)

```json
{
  "version": 1,
  "gravity": 0.005,
  "particleSize": 2.556,
  "invisibleDomainsLayers": 0,
  "worldGeneration": {
    "strategy": "FlowFill",
    "moleculeType": "Propane",
    "density": 0.01,
    "flowSpeed": 32.0,
    "direction": 0.0
  }
}
```

### Client settings file (written by Unity to save folder)

Structure is client-defined. Example:

```json
{
  "camera": {
    "worldX": 150.0,
    "worldY": 75.0,
    "viewportWidth": 300.0
  },
  "displayMode": "Molecules"
}
```

---

## API Changes

### New API Functions

```cpp
// Load substance catalog from JSON file.
// Copies substances.json to cache folder.
// Must be called before SimAPI_Initialize.
// Returns: 0 on success, error code on failure.
int SimAPI_LoadSubstances(const char* path);

// Get loaded substance data as JSON string.
// Call with buf=nullptr to get required buffer size.
// Returns: required buffer size (including null terminator).
int SimAPI_GetSubstancesJson(char* buf, int bufSize);

// Save current simulation state.
// Creates save folder, copies cache contents,
// flushes active domains from GPU to save folder.
// Returns: 0 on success, error code on failure.
int SimAPI_Save(const char* directoryPath);

// Load simulation from a save folder.
// Copies save contents to cache, initializes simulation.
// Returns: 0 on success, error code on failure.
int SimAPI_Load(const char* directoryPath);
```

### Modified API Functions

```cpp
// SimSettings struct — simplified.
// LJType/MoleculeType arrays removed (now in substances.json).
// Remaining fields:
struct SimSettings {
    float gravity;
    float particleSize;
    int invisibleDomainsLayers;
    WorldGenerationSettings worldGeneration;
};

// WorldGenerationSettings.moleculeType changes from int index
// to molecule name (string reference into loaded catalog).

// SimAPI_Initialize(SimSettings) — unchanged signature,
// but now takes substances from the previously loaded catalog.
// Writes settings.json to cache folder.
```

### Unchanged API Functions

```
SimAPI_Shutdown
SimAPI_Update
SimAPI_UpdateCamera
SimAPI_RegisterUnityRender
SimAPI_UpdateUnityBuffer
SimAPI_SpawnMolecules
SimAPI_RemoveMolecules
```

---

## Save/Load Operations

### Save

```
1. Pause simulation
2. Create save directory
3. In parallel:
   a. Copy cache folder → save directory
      (substances.json + settings.json + inactive domain .spp files)
   b. Flush active domains from GPU → save directory
      (D2H transfer + LZ4 compression + .spp files)
4. Client writes its own settings file to save directory
5. Resume simulation
```

### Load

```
1. Copy save directory → cache folder
2. Sim.dll reads substances.json from cache
3. Sim.dll reads settings.json from cache
4. Sim.dll initializes simulation
   (domains load from cache on demand as camera moves)
5. Client reads its own settings file from save directory
   (restores camera, display mode, etc.)
```

### Save Folder Structure

```
saves/my_save/
├── substances.json          ← atom/molecule definitions
├── settings.json            ← scenario parameters
├── client_settings.json     ← camera, display mode (client-managed)
└── world_0/
    ├── r_0_0.spp            ← domain page (existing LZ4 format)
    ├── r_0_1.spp
    ├── r_1_0.spp
    └── ...
```

---

## Dependencies

- **nlohmann/json** — header-only JSON parser, added as git submodule in `external/nlohmann_json/`. MIT license.

---

## What Does NOT Change

- Compile-time constants (.h config files): domain dimensions, array limits, alignment, grid layout
- Kernel pipeline: no modifications to CUDA kernels
- Cache system (.spp format): LZ4 compression, spatial page structure, pinned buffer pool
- Internal lookup tables: same builders, but data source changes from SimSettings struct to loaded catalog
