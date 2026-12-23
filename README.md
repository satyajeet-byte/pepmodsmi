# PepModSMI — Modified Peptide to SMILES Web App & CLI

[Python 3.10+](https://www.google.com/search?q=https%3A%2F%2Fwww.python.org%2F) [FastAPI](https://www.google.com/search?q=https%3A%2F%2Ffastapi.tiangolo.com%2F) [RDKit](https://www.google.com/search?q=https%3A%2F%2Fwww.rdkit.org%2F) [Docker](https://www.google.com/search?q=https%3A%2F%2Fwww.docker.com%2F)

A public web application, REST API, and Python CLI for converting **chemically modified peptide sequences (MAP format)** into **isomeric SMILES**, **2D chemical structures**, and **physicochemical properties** using RDKit.

> **Live Web App:** https://pepmodsmi.onrender.com<br>
> **Interactive API Docs:** https://pepmodsmi.onrender.com/docs

Built as a public web deployment of [raghavagps/pepmodsmi](https://github.com/raghavagps/pepmodsmi) (Prof. G. P. S. Raghava's group, IIIT Delhi).

---

## Key Features

### Web Interface

* **Single-Sequence Converter:** Converts MAP-formatted peptides into canonical/isomeric SMILES with a live, color-coded residue chain visualizer distinguishing standard L-amino acids, D-amino acids, PTMs/terminal/non-natural residues, and cyclizations.
* **2D Structure Viewer & Export:** Renders crisp RDKit 2D SVG structures with zoom/fit controls and one-click **SVG** and **MOL** downloads.
* **Physicochemical Properties:** Automatically computes Molecular Formula, Molecular Weight, Exact Mass, Crippen LogP, TPSA, HBD/HBA, Rotatable Bonds, and Heavy Atom count.
* **Interactive Modifications Catalogue (1,653 entries):** Searchable and filterable by Amino Acid, Modification Type, PDB code, or MAP tag, with direct RCSB PDB ligand links and one-click **Insert** into the sequence builder.
* **Batch Conversion:** Drag-and-drop `.txt` or `.fasta` upload (or paste up to 500 sequences) with summary metrics, row-level error reporting, and **CSV** export.
* **Interactive Syntax Guide:** Complete MAP syntax reference with one-click **Try in Converter** buttons.

### SEO Improvements

* **Titles and descriptions:** Every page has its own title and meta description for search engines.
* **Separate pages:** The four tabs have their own URLs: [Convert](https://pepmodsmi.onrender.com/), [Modifications](https://pepmodsmi.onrender.com/catalogue), [Batch](https://pepmodsmi.onrender.com/batch) and [Syntax guide](https://pepmodsmi.onrender.com/syntax).
* **Sitemap and robots file:** [`sitemap.xml`](https://pepmodsmi.onrender.com/sitemap.xml) and [`robots.txt`](https://pepmodsmi.onrender.com/robots.txt) give search engines the list of pages.
* **Intro and visual FAQ:** The home page explains SMILES, MAP format, cyclic peptides and batch conversion with pictures and little text.

### Core Chemistry Support

* 20 standard L-amino acids
* D-amino acids (stereochemistry inversion via `{d}`)
* Post-translational modifications (`{ptm:CODE}`)
* N-terminal and C-terminal modifications (`{nt:CODE}`, `{ct:CODE}`)
* Non-natural residues (`{nnr:CODE}`)
* Peptide cyclization (head-to-tail `{cyc:n-c}` and disulfide/residue bridges `{cyc:i-j}`)

---

## Repository Structure

```text
pepmodsmi/
├── web_app.py                 # FastAPI backend (/api/convert, /api/batch, /api/catalogue, /api/health)
├── stitch.py                  # Core MAP sequence-to-SMILES engine & CLI
├── static/
│   └── index.html             # Redesigned web interface (Convert, Modifications, Batch, Syntax)
├── data/
│   └── merged_final_data.json # 1,653-entry residue and modification database
├── Dockerfile                 # Production container (Render & Hugging Face Spaces compatible)
├── .dockerignore
├── requirements.txt           # Python dependencies (RDKit, FastAPI, Uvicorn)
├── LICENSE
└── README.md
```

---

## Quick Start

### 1. Run the Web App Locally

```bash
git clone https://github.com/satyajeet-byte/pepmodsmi.git
cd pepmodsmi
pip install -r requirements.txt
uvicorn web_app:app --reload
```

Open **`http://127.0.0.1:8000`** in your browser (or **`http://127.0.0.1:8000/docs`** for Swagger API docs).

### 2. Run with Docker

```bash
docker build -t pepmodsmi .
docker run -p 7860:7860 pepmodsmi
```

Open **`http://localhost:7860`**.

### 3. Use the Command-Line Tool (`stitch.py`)

**Single sequence:**

```bash
python stitch.py "ACDA{d}GHIKW"
```

**Batch processing (`.txt` or `.fasta`):**

```bash
python stitch.py -i input.fasta -o output.csv
```

* Supported inputs: `.txt` (one MAP sequence per line) and `.fasta` (standard FASTA headers + sequences).
* Output columns: `ID,sequence,SMILES` written to `output.csv`, with any failed rows logged to `output.csv.errors`.

---

## REST API Endpoints

| Method | Endpoint | Description |
| :--- | :--- | :--- |
| `GET` | `/api/health` | Health check and loaded modification count (`1,653`) |
| `POST` | `/api/convert` | Convert a single MAP sequence to SMILES, 2D SVG, MOL block, and RDKit properties |
| `POST` | `/api/batch` | Convert an uploaded `.txt` or `.fasta` file (up to 500 sequences) and return JSON + CSV |
| `GET` | `/api/catalogue` | Search and paginate modifications (`q`, `aa`, `mod_type`, `limit`, `offset`) |

**Example `curl` request:**

```bash
curl -X POST http://127.0.0.1:8000/api/convert \
  -H "Content-Type: application/json" \
  -d '{"sequence": "ACDA{d}GHIKW", "include_svg": false, "include_molblock": false}'
```

---

## MAP Sequence Syntax

| Feature | Syntax | Example |
| :--- | :--- | :--- |
| Standard Amino Acids | 20 single-letter codes | `ACDEFG` |
| D-Amino Acid | `X{d}` | `A{d}CYQS` |
| Post-Translational Mod | `X{ptm:CODE}` | `A{ptm:mod}C` |
| N- / C-Terminal Mod | `X{nt:CODE}` / `X{ct:CODE}` | `A{nt:DiMe1}CDEF` |
| Non-Natural Residue | `{nnr:CODE}` | `AG{nnr:CODE}KPW` |
| Head-to-Tail Cyclization | `{cyc:n-c}` | `ACDE{cyc:n-c}` |
| Disulfide / Residue Bridge | `{cyc:i-j}` | `ACDC{cyc:2-4}` |

> Browse the **Modifications** tab in the web app to look up exact `User Input` / `MAP notation` tags for all 1,653 supported chemistries.

---

## How It Works

1. **Parsing:** Tokenizes the MAP string into standard residues, modification tags, and cyclization rules.
2. **Database Lookup:** Resolves modifications and non-natural residues against `data/merged_final_data.json`.
3. **Molecule Construction:** Converts each residue into an RDKit molecule with tagged N- and C-terminal attachment points.
4. **Backbone Stitching:** Joins residues sequentially via peptide bonds.
5. **Cyclization & Stereochemistry:** Applies head-to-tail or residue-to-residue ring closures and inverts chiral centers for D-amino acids.
6. **Descriptor & 2D Rendering:** Computes physicochemical descriptors and generates a 2D vector structure via RDKit `MolDraw2DSVG`.

---

## Credits & License

* **Core Algorithm & Modification Database:** [raghavagps/pepmodsmi](https://github.com/raghavagps/pepmodsmi) — Raghava Lab, Department of Computational Biology, IIIT Delhi.
* **Web Interface, FastAPI Server & Docker Deployment:** [satyajeet-byte/pepmodsmi](https://github.com/satyajeet-byte/pepmodsmi).
* Distributed under the terms of the repository [LICENSE](https://www.google.com/search?q=.%2FLICENSE).
