"""FastAPI app for the FGFR2-based liver cancer gene signature.

Serves the web pages and two prediction endpoints:
- POST /predict       one sample, sent as a list of expression values
- POST /predict_geo   a GEO Series Matrix file, one prediction per sample
"""
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from fastapi import FastAPI, File, HTTPException, UploadFile
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from preprocessing import GeoFormatError, parse_series_matrix

BASE_DIR = Path(__file__).parent
PAGES = {"index.html", "dataset.html", "results.html", "FGFR2_WorkFlow_Chart.html"}
MAX_UPLOAD_BYTES = 50 * 1024 * 1024  # 50 MB

# Pipeline: KNN imputer -> scaler -> random forest (scikit-learn 1.6.1)
model = joblib.load(BASE_DIR / "random_forest_pipeline_imputer.pkl")
N_FEATURES = model.n_features_in_
# Gene names in training order, if the pipeline was trained on a named table
MODEL_GENES = [str(g) for g in getattr(model, "feature_names_in_", [])]
# Column of predict_proba that holds the probability of class 1 (tumour)
TUMOUR_COLUMN = list(model.classes_).index(1)

app = FastAPI(title="FGFR2 Liver Cancer Analysis Tool")
app.mount("/static", StaticFiles(directory=BASE_DIR / "static"), name="static")


# ---------- pages ----------

@app.get("/")
def home():
    return FileResponse(BASE_DIR / "index.html")


@app.get("/{page}")
def page(page: str):
    if page not in PAGES:
        raise HTTPException(404, "Page not found.")
    return FileResponse(BASE_DIR / page)


# ---------- predictions ----------

class ExpressionValues(BaseModel):
    expression_values: list[float]  # Pydantic rejects anything that is not a number


@app.post("/predict")
def predict(data: ExpressionValues):
    values = np.array(data.expression_values, dtype=float).reshape(1, -1)
    if values.shape[1] != N_FEATURES:
        raise HTTPException(
            400, f"Input has {values.shape[1]} values, but the model expects {N_FEATURES}.")
    if MODEL_GENES:  # name the columns so they line up with the genes the model was trained on
        values = pd.DataFrame(values, columns=MODEL_GENES)
    probability = float(model.predict_proba(values)[0][TUMOUR_COLUMN])
    return {"prediction": int(model.predict(values)[0]), "probability": probability}


@app.post("/predict_geo")
async def predict_geo(file: UploadFile = File(...)):
    content = await file.read()
    if len(content) > MAX_UPLOAD_BYTES:
        raise HTTPException(413, "File is larger than 50 MB.")

    try:
        samples = parse_series_matrix(content.decode("utf-8", errors="replace"))
    except GeoFormatError as e:
        raise HTTPException(400, str(e))

    if MODEL_GENES:
        missing = [g for g in MODEL_GENES if g not in samples.columns]
        if missing:
            raise HTTPException(
                400, f"The file is missing {len(missing)} panel genes: {', '.join(missing)}")
        samples = samples[MODEL_GENES]
    elif samples.shape[1] != N_FEATURES:
        raise HTTPException(
            400, f"The file has {samples.shape[1]} genes, but the model expects {N_FEATURES}.")

    # Empty or non-numeric cells become missing values. The pipeline's KNN imputer fills them
    # from the training data, and the response reports how many there were.
    missing_values = int(samples.isna().sum().sum())
    probabilities = model.predict_proba(samples)[:, TUMOUR_COLUMN]

    return {
        "results": [{"sample_id": str(sample), "probability": float(p)}
                    for sample, p in zip(samples.index, probabilities)],
        "missing_values": missing_values,
    }
