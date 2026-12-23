import csv
import io
import json
from pathlib import Path
from typing import Optional

from fastapi import FastAPI, File, HTTPException, Query, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from stitch import load_databases, sequence_to_smiles

BASE_DIR = Path(__file__).resolve().parent
DB_PATH = BASE_DIR / "data" / "merged_final_data.json"
STATIC_DIR = BASE_DIR / "static"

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


@app.get("/")
def serve_index():
    index_file = STATIC_DIR / "index.html"
    if index_file.exists():
        return FileResponse(str(index_file))
    return JSONResponse({"status": "ok", "docs": "/docs", "message": "PepModSMI API is running."})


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
