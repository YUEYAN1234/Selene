# Selene — Protein Design Platform

Selene is a local, end-to-end protein design workbench. It combines **RFD4-Proteina** de novo binder generation, **OpenFold3** refolding and confidence evaluation, automated screening metrics, and **AutoDock Vina / LightDock** molecular docking behind a dark-themed browser UI with interactive 3D molecular visualization.

> **Status:** research software for local use. All numeric results come from real model runs; the repository does not contain demo data or model weights.

<p align="center">
  <img src="docs/selene-home.jpg" alt="Selene home page" width="780">
</p>

## Features

- **Substrate upload** — SDF / MOL / MOL2 / SMILES small molecules and PDB / mmCIF proteins, DNA, RNA or protein–ligand complexes.
- **Interactive hotspot selection** — click atoms in the 3D viewer (3Dmol.js is bundled locally; no CDN required) with hover atom information.
- **RFD4-Proteina design** — generates binder candidates conditioned on substrate coordinates and selected hotspot atoms.
- **OpenFold3 refolding** — independent refolding and confidence evaluation of each design.
- **Screening metrics** — unknown residues, CA step geometry, interface BSA (translation-invariant Shrake–Rupley), backbone RMSD, binder RMSD, pLDDT, ipTM, min iPAE and hotspot contacts.
- **Composite score** — lower is better:
  ```
  score = max(0, binder_rmsd) + 0.1 * max(0, 100 - pLDDT) + 0.005 * max(0, 800 - BSA)
  ```
- **Docking** — AutoDock Vina + Meeko for small-molecule ligands; LightDock (pyDockDNA) for nucleic-acid macromolecules.
- **Result export** — download a zip containing structures, metrics CSV, job metadata, docking results and `export_manifest.json`.

## Project Structure

```text
selene/
├── backend/
│   ├── app.py          # FastAPI application and API endpoints
│   ├── jobs.py         # design queue, OpenFold3 refold pipeline, docking jobs, export
│   ├── metrics.py      # SASA/BSA, RMSD, CA geometry, eval CSV parsing, composite score
│   ├── molecule.py     # molecule parsing and normalized structure preparation
│   ├── docking.py      # Vina / LightDock integrations
│   └── config.py       # paths, environment variables and limits
├── frontend/           # single-page UI, bundled 3Dmol.js, viewer and interaction logic
├── tools/
│   ├── vina            # AutoDock Vina 1.2.5 Linux x86_64 binary
│   └── apptainer       # bwrap-based Apptainer wrapper for the unpacked OpenFold3 runtime
├── tests/              # Python regression tests and Node/Bun frontend simulation
├── start.sh            # service launcher (loopback by default)
├── requirements.txt    # direct Python dependencies
├── requirements-lock.txt
└── README.md
```

Runtime results are written under `data/` (`uploads/`, `jobs/`, `dockings/`, `tmp/`). `data/` is git-ignored and created automatically.

## Requirements

- Linux x86_64 (the bundled Vina binary is Linux x86_64; on other platforms install Vina separately and update `tools/vina`).
- Python **3.12** (3.11+ should work).
- NVIDIA GPU with CUDA for RFD4-Proteina and OpenFold3 (an 8 GB laptop GPU is sufficient when tasks run serially; larger proteins need more memory).
- **External model runtimes** (not included in this repository because of size and license constraints):
  - RFD4-Proteina with `rfd4-generate` and `rfd4-evaluate` entry points and its Python environment.
  - OpenFold3 weights and inference runtime used by `rfd4-evaluate`.

### Expected model runtime layout

By default Selene looks for the model workspace at `~/RF4_newdesign` (override with `RF4_ROOT`):

```text
$RF4_ROOT/
├── scripts/rfd4_env.sh                     # shell script that activates the RFD4 environment
├── vendor/RFD4-Proteina/
│   └── .venv/bin/
│       ├── rfd4-generate
│       └── rfd4-evaluate
└── .cache/of3_rootfs/                      # optional: unpacked OpenFold3 runtime for tools/apptainer
```

Selene calls `rfd4-generate` and `rfd4-evaluate` through `$RF4_ROOT/vendor/RFD4-Proteina/.venv/bin/`. Install those projects following their upstream instructions and point `RF4_ROOT` to the workspace. The UI health pill reports whether the model and Vina entry points are present.

> **Without the external model runtime** you can still browse the UI, upload molecules, select hotspots, inspect the API and run unit tests, but design/refold jobs cannot execute. Small-molecule docking also needs `mk_prepare_ligand.py` / `mk_prepare_receptor.py` from Meeko in the platform venv (installed with `meeko`).

## Quick Start

```bash
git clone <your-repository-url> selene
cd selene

python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Optional: point to the external model workspace
export RF4_ROOT="$HOME/RF4_newdesign"

# Start the server (defaults to 127.0.0.1:8765)
./start.sh
```

Open <http://127.0.0.1:8765/> in a browser.

### Environment Variables

| Variable | Default | Purpose |
| --- | --- | --- |
| `SELENE_ROOT` | repository root | Platform root directory |
| `SELENE_DATA_DIR` | `$SELENE_ROOT/data` | Runtime data directory |
| `RF4_ROOT` | `~/RF4_newdesign` | External RFD4-Proteina / OpenFold3 workspace |
| `SELENE_HOST` | `127.0.0.1` | Bind address; keep loopback unless you add access control |
| `PORT` | `8765` | HTTP port |
| `SELENE_MAX_UPLOAD_BYTES` | `52428800` (50 MiB) | Maximum upload size |
| `SELENE_MAX_SMILES_CHARS` | `10000` | Maximum SMILES text length |
| `SELENE_MAX_QUEUE` | `20` | Maximum queued design jobs |
| `SELENE_MAX_CONCURRENT_DOCK` | `1` | Concurrent docking workers |

### Optional: nucleic-acid docking with LightDock

Selene expects LightDock in `.venv-dock/`:

```text
.venv-dock/bin/lightdock3_setup.py
.venv-dock/bin/lightdock3.py
.venv-dock/bin/lgd_rank.py
.venv-dock/bin/lgd_top.py
```

Install LightDock from its upstream repository into `.venv-dock` with `pyDockDNA` support. Small-molecule docking requires only Meeko and `tools/vina`.

## Usage

1. **Upload substrate** — drag and drop a molecule file or enter SMILES. A normalized structure and viewer representation are generated.
2. **Select hotspots** — enable hotspot picking, click atoms in the viewer (hover shows atom details), then continue.
3. **Configure design** — set minimum/maximum binder length (10–600 residues, range ≤ 200), number of designs (1–50) and random seed.
4. **Run** — submit the job. The UI shows generation progress, then OpenFold3 refolding and metric evaluation. Tasks run in a background queue; GPU-heavy stages are serialized to avoid OOM.
5. **Review candidates** — sort by composite score, BSA, RMSD, pLDDT or hotspot distance; inspect designs, refolded structures, overlays and per-result failure states.
6. **Dock** — select up to 20 candidates, supply a ligand (original substrate, SDF/MOL2/SMILES upload, or SMILES), and run Vina (small molecules) or LightDock (DNA/RNA).
7. **Download** — export a result archive with structures, `metrics_summary.csv`, docking results, job metadata and `export_manifest.json`.

### API overview

| Method & path | Purpose |
| --- | --- |
| `POST /api/upload` | Upload a molecule or SMILES |
| `GET /api/uploads/{id}` | Upload metadata and atoms |
| `GET /api/uploads/{id}/structure?fmt=pdb\|sdf` | Viewer structure |
| `POST /api/design` | Submit a design job |
| `GET /api/jobs` | List jobs (supports `limit`, `offset`) |
| `GET /api/jobs/{id}` | Job details |
| `GET /api/jobs/{id}/structure/{result_id}/{kind}` | Design/refold structure |
| `GET /api/jobs/{id}/download` | Download job archive |
| `POST /api/jobs/{id}/dock` | Submit a docking job |
| `GET /api/dockings/{id}` | Docking details |
| `GET /api/health` | Liveness + dependency readiness |
| `GET /api/health/live` | Process liveness only |

Missing resources return `404`, corrupted stored records return `422`, and internal failures return a generic `500` without leaking absolute paths.

## Development & Tests

```bash
cd selene
.venv/bin/python -B -m unittest discover -s tests -v
```

The suite covers evaluation attribution, CSV parsing, geometry invariants (known sphere area, translation invariance, independent brute-force SASA reference), BSA, score calculation, failed/partial/interrupted task states, concurrent archive snapshots, HTTP error semantics, upload transactions and a Bun/Node frontend simulation for history restore, draft cleanup and request races.

Frontend interaction regression can be run directly when Node.js or Bun is installed:

```bash
bun tests/frontend_sim.mjs   # or: node tests/frontend_sim.mjs
```

## Security Notes

- The server listens on `127.0.0.1` by default and has **no built-in user authentication or multi-tenant isolation**. If you bind to a non-loopback address, put it behind an authenticated reverse proxy and restrict who can access job lists, uploads and downloads.
- Uploads are limited by size; queue depth and docking concurrency are bounded; the service marks leftover queued/running jobs as `interrupted` on restart.
- Exported archives use a fresh temporary file per request and exclude nested `.zip` files.

## License & Third-party Components

This project is released under the MIT License — see [LICENSE](LICENSE). Third-party tools keep their own licenses: RFD4-Proteina, OpenFold3, AutoDock Vina, Meeko, LightDock, 3Dmol.js, RDKit, Gemmi and others. Model weights and third-party binaries are not bundled except the Vina executable under `tools/`.
