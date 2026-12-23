import csv
import html
import io
import json
import os
import re
from pathlib import Path
from typing import Optional

from fastapi import FastAPI, File, HTTPException, Query, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import HTMLResponse, PlainTextResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from stitch import load_databases, sequence_to_smiles

BASE_DIR = Path(__file__).resolve().parent
DB_PATH = BASE_DIR / "data" / "merged_final_data.json"
STATIC_DIR = BASE_DIR / "static"

# Public address of the site, used in canonical links. Set SITE_URL when the site moves.
SITE_URL = os.environ.get("SITE_URL", "https://pepmodsmi.onrender.com").rstrip("/")

# One entry per tab. Each has its own URL, title and description for search engines.
PAGES = {
    "converter": {
        "path": "/",
        "title": "Peptide to SMILES Converter for Modified Peptides - PepModSMI",
        "description": "Convert modified peptide sequences in MAP format to SMILES, 2D structure and molecular properties. Supports D-amino acids, PTMs and cyclic peptides.",
        "heading": "Modified Peptide to SMILES Converter",
    },
    "catalogue": {
        "path": "/catalogue",
        "title": "Peptide Modification Catalogue with MAP Codes - PepModSMI",
        "description": "Browse 1,650+ amino acid modifications and non-natural residues with their MAP codes. Filter by amino acid or modification type.",
        "heading": "Peptide Modification Catalogue",
    },
    "batch": {
        "path": "/batch",
        "title": "Batch Peptide to SMILES Conversion (TXT, FASTA) - PepModSMI",
        "description": "Convert up to 500 modified peptide sequences to SMILES at once from a TXT or FASTA file and download the results as CSV.",
        "heading": "Batch Peptide to SMILES Conversion",
    },
    "syntax": {
        "path": "/syntax",
        "title": "MAP Format Syntax for Modified Peptides - PepModSMI",
        "description": "How to write PTMs, terminal modifications, D-amino acids, non-natural residues and cyclization in MAP format, with examples.",
        "heading": "MAP Format Syntax Guide",
    },
}

MAX_SEQ_LEN = 2000
MAX_BATCH_SIZE = 500

# Load databases once at startup
USER_DB, MAP_DB, NNR_DB = load_databases(str(DB_PATH))
with open(DB_PATH, encoding="utf-8") as f:
    CATALOGUE_RAW = json.load(f)

app = FastAPI(
    title="PepModSMI Web API",
    description="Convert modified peptide sequences (MAP format) into SMILES, 2D structures, and properties.",
    version="1.0.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

if STATIC_DIR.exists():
    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")


class ConvertRequest(BaseModel):
    sequence: str = Field(..., min_length=1, max_length=MAX_SEQ_LEN)
    include_svg: bool = True
    include_molblock: bool = True


def mol_to_svg(mol: Chem.Mol, width: int = 680, height: int = 340) -> str:
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def compute_properties(mol: Chem.Mol) -> dict:
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(Descriptors.MolWt(mol), 3),
        "exact_mass": round(Descriptors.ExactMolWt(mol), 4),
        "logp": round(Crippen.MolLogP(mol), 3),
        "tpsa": round(Descriptors.TPSA(mol), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
    }


def parse_batch_text(text: str, filename: str) -> list[tuple[str, str]]:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []
    is_fasta = filename.lower().endswith((".fa", ".fasta")) or lines[0].startswith(">")
    records: list[tuple[str, str]] = []
    if is_fasta:
        header, seq_parts = None, []
        for ln in lines:
            if ln.startswith(">"):
                if header is not None and seq_parts:
                    records.append((header, "".join(seq_parts)))
                header = ln[1:].strip() or f"seq_{len(records) + 1}"
                seq_parts = []
            else:
                seq_parts.append(ln)
        if header is not None and seq_parts:
            records.append((header, "".join(seq_parts)))
    else:
        for idx, ln in enumerate(lines, start=1):
            records.append((f"seq_{idx}", ln))
    return records


def replace_once(pattern: str, value: str, page: str) -> str:
    """Replace the single match of pattern; fail loudly if index.html no longer has it."""
    page, count = re.subn(pattern, lambda m: m.group(1) + value + m.group(2), page, flags=re.S)
    if count != 1:
        raise RuntimeError(f"index.html: expected 1 match for {pattern!r}, found {count}")
    return page


def catalogue_rows(items: list[dict]) -> str:
    """Plain table rows, so the first catalogue page is readable without JavaScript."""
    rows = []
    for item in items:
        cells = (
            item.get("Natural Amino Acid"),
            item.get("Modifications"),
            item.get("Type"),
            item.get("User Input") or item.get("MAP notation"),
            item.get("Actual PDB code"),
        )
        rows.append("<tr>" + "".join(f'<td class="px-4 py-2.5">{html.escape(str(c or ""))}</td>' for c in cells) + "<td></td></tr>")
    return "".join(rows)


def render_page(tab: str) -> str:
    """Fill index.html with one tab's title, description, heading and visible section."""
    info = PAGES[tab]
    url = html.escape(SITE_URL + info["path"])
    title, description = html.escape(info["title"]), html.escape(info["description"])
    page = (STATIC_DIR / "index.html").read_text(encoding="utf-8")

    page = replace_once(r"(<title>).*?(</title>)", title, page)
    page = replace_once(r'(<meta name="description" content=").*?(")', description, page)
    page = replace_once(r'(<link rel="canonical" href=").*?(")', url, page)
    page = replace_once(r'(<meta property="og:title" content=").*?(")', title, page)
    page = replace_once(r'(<meta property="og:description" content=").*?(")', description, page)
    page = replace_once(r'(<meta property="og:url" content=").*?(")', url, page)
    page = replace_once(r'(<span id="page-heading"[^>]*>).*?(</span>)', html.escape(info["heading"]), page)

    page = replace_once(r'("@type": "WebApplication".*?"url": ").*?(")', SITE_URL + "/", page)

    client_pages = {name: {**p, "url": SITE_URL + p["path"]} for name, p in PAGES.items()}
    data = json.dumps(client_pages).replace("<", "\\u003c")
    page = replace_once(r'(<script type="application/json" id="page-data">).*?(</script>)', data, page)

    if tab != "converter":
        page = replace_once(r'(<section id="tab-converter" class="tab-panel)( )', " hidden", page)
        page = replace_once(rf'(<section id="tab-{tab}" class="tab-panel) hidden(.*?>)', "", page)
    if tab == "catalogue":
        page = replace_once(r'(<tbody id="cat-tbody"[^>]*>).*?(</tbody>)', catalogue_rows(CATALOGUE_RAW[:50]), page)
    return page


RENDERED_PAGES = {name: render_page(name) for name in PAGES}


def add_page_route(tab: str) -> None:
    def serve_page():
        return HTMLResponse(RENDERED_PAGES[tab])

    app.add_api_route(PAGES[tab]["path"], serve_page, methods=["GET", "HEAD"], include_in_schema=False)


for _tab in PAGES:
    add_page_route(_tab)


@app.api_route("/robots.txt", methods=["GET", "HEAD"], include_in_schema=False)
def robots():
    return PlainTextResponse(f"User-agent: *\nAllow: /\n\nSitemap: {SITE_URL}/sitemap.xml\n")


@app.api_route("/sitemap.xml", methods=["GET", "HEAD"], include_in_schema=False)
def sitemap():
    urls = "".join(f"  <url><loc>{html.escape(SITE_URL + p['path'])}</loc></url>\n" for p in PAGES.values())
    body = f'<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n{urls}</urlset>\n'
    return Response(body, media_type="application/xml")


@app.get("/api/health")
def health():
    return {"status": "ok", "catalogue_entries": len(CATALOGUE_RAW)}


@app.post("/api/convert")
def convert_single(req: ConvertRequest):
    seq = req.sequence.strip()
    try:
        smiles = sequence_to_smiles(seq, USER_DB, MAP_DB, NNR_DB)
    except KeyError as e:
        raise HTTPException(
            status_code=400,
            detail=f"Unknown amino acid residue {e}. Use standard 20 single-letter codes or valid MAP syntax.",
        )
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise HTTPException(status_code=500, detail="Generated SMILES could not be parsed by RDKit.")

    res = {
        "sequence": seq,
        "smiles": smiles,
        "properties": compute_properties(mol),
    }
    if req.include_svg:
        res["svg"] = mol_to_svg(mol)
    if req.include_molblock:
        res["molblock"] = Chem.MolToMolBlock(mol)
    return res


@app.post("/api/batch")
async def convert_batch(file: UploadFile = File(...)):
    raw = await file.read()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 plain text (.txt or .fasta).")

    records = parse_batch_text(text, file.filename or "input.txt")
    if not records:
        raise HTTPException(status_code=400, detail="No sequences found in uploaded file.")
    if len(records) > MAX_BATCH_SIZE:
        raise HTTPException(
            status_code=400,
            detail=f"Batch limit is {MAX_BATCH_SIZE} sequences per request (received {len(records)}).",
        )

    results, errors = [], []
    for seq_id, seq in records:
        try:
            smi = sequence_to_smiles(seq, USER_DB, MAP_DB, NNR_DB)
            mol = Chem.MolFromSmiles(smi)
            mw = round(Descriptors.MolWt(mol), 3) if mol else None
            formula = rdMolDescriptors.CalcMolFormula(mol) if mol else None
            results.append({"id": seq_id, "sequence": seq, "smiles": smi, "formula": formula, "mw": mw})
        except KeyError as e:
            errors.append({"id": seq_id, "sequence": seq, "error": f"Unknown residue {e}"})
        except Exception as e:
            errors.append({"id": seq_id, "sequence": seq, "error": str(e)})

    csv_buf = io.StringIO()
    writer = csv.DictWriter(csv_buf, fieldnames=["id", "sequence", "smiles", "formula", "mw"])
    writer.writeheader()
    writer.writerows(results)

    return {
        "total": len(records),
        "succeeded": len(results),
        "failed": len(errors),
        "results": results,
        "errors": errors,
        "csv": csv_buf.getvalue(),
    }


@app.get("/api/catalogue")
def search_catalogue(
    q: Optional[str] = Query(default=None, description="Search keyword"),
    aa: Optional[str] = Query(default=None, description="Filter by Natural Amino Acid"),
    mod_type: Optional[str] = Query(default=None, description="Filter by modification Type"),
    limit: int = Query(default=50, ge=1, le=200),
    offset: int = Query(default=0, ge=0),
):
    items = CATALOGUE_RAW
    if aa:
        aa_low = aa.lower()
        items = [x for x in items if aa_low in str(x.get("Natural Amino Acid", "")).lower()]
    if mod_type:
        t_low = mod_type.lower()
        items = [x for x in items if t_low in str(x.get("Type", "")).lower()]
    if q:
        q_low = q.lower()
        items = [
            x
            for x in items
            if any(
                q_low in str(x.get(field, "")).lower()
                for field in ("Natural Amino Acid", "Modifications", "Actual PDB code", "MAP notation", "User Input", "Type")
            )
        ]

    return {
        "total": len(items),
        "offset": offset,
        "limit": limit,
        "items": items[offset : offset + limit],
    }
