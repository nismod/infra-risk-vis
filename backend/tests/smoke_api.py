"""Smoke-test the backend over HTTP with disposable raster and PostGIS fixtures."""

from io import BytesIO
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import urlopen

import mercantile
import numpy as np
from PIL import Image
import psycopg
import rasterio
from rasterio.transform import from_bounds
from terracotta import get_driver

from irv_metrics.config import load_catalogue
from irv_metrics.loaders.common import (
    begin_load,
    ensure_series,
    finish_load,
    insert_area,
    seed_catalogue,
)
from irv_metrics.queries import CGAZ


HOST = "127.0.0.1"
PORT = 8888
TILE_SIZE = 256
TILE_XYZ = (3, 7, 4)
FACILITIES = "exposure/healthcare-facilities"


def prepare_database():
    subprocess.run([sys.executable, "-m", "alembic", "upgrade", "head"], check=True)
    with psycopg.connect() as connection, connection.cursor() as cursor:
        cursor.execute(
            "INSERT INTO feature_layers (layer_name, sector, subsector, asset_type)"
            " VALUES ('smoke', 'transport', 'road', 'bridge')"
        )
        cursor.execute(
            "INSERT INTO features (id, string_id, layer, properties, geom)"
            " VALUES (1, 'smoke-bridge', 'smoke', '{\"name\": \"Smoke Bridge\"}',"
            " ST_SetSRID(ST_MakePoint(36, 0), 4326))"
        )
        cursor.execute("SET LOCAL search_path TO metrics, public")
        seed_catalogue(cursor, load_catalogue())
        cursor.execute(
            "INSERT INTO country (iso3, name, boundary_set) VALUES ('ZZA', 'Zedland', %s)",
            (CGAZ,),
        )
        area_key = insert_area(cursor, CGAZ, "ZZA", 0, "Zedland")
        cursor.execute("INSERT INTO area_country VALUES (%s, 'ZZA', 1)", (area_key,))
        facts = {
            (FACILITIES, "count", ()): 7,
            (FACILITIES, "per_100k", (("demographic_group", "female"),)): 13.5,
        }
        series = ensure_series(cursor, facts)
        load_id = begin_load(cursor, FACILITIES, CGAZ, "ZZA", "image smoke fixture")
        cursor.executemany(
            "INSERT INTO observation (series_id, area_key, value) VALUES (%s, %s, %s)",
            [(series[key], area_key, value) for key, value in facts.items()],
        )
        finish_load(cursor, load_id)


def prepare_tiles(directory: Path):
    raster = directory / "flood.tif"
    with rasterio.open(
        raster,
        "w",
        driver="GTiff",
        width=TILE_SIZE,
        height=TILE_SIZE,
        count=1,
        dtype="float32",
        nodata=-9999,
        crs="EPSG:3857",
        transform=from_bounds(*mercantile.xy_bounds(*TILE_XYZ), TILE_SIZE, TILE_SIZE),
    ) as dataset:
        values = np.linspace(0, 5, TILE_SIZE**2, dtype="float32")
        dataset.write(values.reshape(TILE_SIZE, TILE_SIZE), 1)

    driver = get_driver(str(directory / "terracotta_aqueduct"), provider="sqlite")
    driver.create(["hazard"])
    with driver.connect():
        driver.insert(("fluvial",), str(raster))


def get(path: str, **params):
    url = f"http://{HOST}:{PORT}{path}"
    if params:
        url += "?" + urlencode(params)
    return urlopen(url, timeout=3)


def get_json(path: str, **params):
    with get(path, **params) as response:
        assert response.headers.get_content_type() == "application/json"
        return json.load(response)


def wait_for_openapi(server: subprocess.Popen):
    deadline = time.monotonic() + 20
    while server.poll() is None:
        try:
            return get_json("/openapi.json")
        except URLError as error:
            if time.monotonic() >= deadline:
                raise RuntimeError("Backend did not answer /openapi.json") from error
            time.sleep(0.2)
    raise RuntimeError(f"Backend exited with status {server.returncode}")


def check_api(directory: Path):
    prepare_database()
    prepare_tiles(directory)
    env = dict(
        os.environ,
        TILEDB_URI=str(directory),
        TC_DRIVER_PROVIDER="sqlite",
        TC_USE_MULTIPROCESSING="false",
        ZARR_BASE_PATH=str(directory / "unused.zarr"),
        IRV_METRICS_DATABASE_URL="",
    )
    with subprocess.Popen(
        [
            sys.executable, "-m", "uvicorn", "backend.app.main:app",
            "--host", HOST, "--port", str(PORT),
        ],
        env=env,
    ) as server:
        try:
            assert "/metrics/v1/datasets" in wait_for_openapi(server)["paths"]
            feature = get_json("/features/1")
            assert feature["string_id"] == "smoke-bridge"
            assert feature["properties"]["name"] == "Smoke Bridge"

            metrics = get_json(
                f"/metrics/v1/countries/ZZA/datasets/{FACILITIES}/values",
                level=0,
                metric="count",
            )
            assert [(row["area_id"], row["value"]) for row in metrics["values"]] == [
                ("ZZA", 7)
            ]
            profile = get_json(f"/metrics/{FACILITIES}/ZZA/profile/ZZA")
            assert profile["count"]["value"] == 7
            assert profile["per_100k"]["female"]["value"] == 13.5

            colors = get_json(
                "/colormap", colormap="blues", stretch_range="[0,5]", num_values=3
            )["colormap"]
            assert len(colors) == 3
            assert all(len(color["rgba"]) == 4 for color in colors)

            x, y, z = TILE_XYZ
            with get(
                f"/tiles/aqueduct/fluvial/{z}/{x}/{y}.png",
                colormap="blues",
                stretch_range="[0,5]",
            ) as response:
                assert response.headers.get_content_type() == "image/png"
                with Image.open(BytesIO(response.read())) as tile:
                    assert tile.format == "PNG"
                    assert tile.size == (TILE_SIZE, TILE_SIZE)
                    assert len(tile.getcolors()) > 1, "Expected varying pixel values"
        finally:
            server.terminate()
            try:
                server.wait(timeout=5)
            except subprocess.TimeoutExpired:
                server.kill()


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        check_api(Path(directory))
    print("OpenAPI, features, metrics, colormap, and PNG tile smoke checks passed")
