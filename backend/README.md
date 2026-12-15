# API backend

Server app, written in Python, includes database definition and etl.

`Dockerfile` shows an example container setup using `uv`.

Outline of dependencies:

- [`uv`](https://docs.astral.sh/uv/) to manage python versions, virtual
  environments and dependencies. Install with
  `curl -LsSf https://astral.sh/uv/install.sh | sh`. It will download Python
  3.10 (see `.python-version`) if the system does not provide it.
- `pyproject.toml` defines the `backend` package and its python dependencies
  - runtime dependencies are under `[project.dependencies]`
  - development and ETL dependencies (geopandas, snakemake etc.) are in the
    `dev` dependency group
  - `uv.lock` pins exact versions, commit it alongside any change to
    `pyproject.toml`
- system library dependencies of python packages include
  `libgdal-dev libgeos-dev libpq-dev libproj-dev`

## Setup with `uv`

From this directory:

```bash
uv sync             # create .venv and install runtime + dev packages
uv sync --no-dev    # runtime packages only (e.g. on a server)
uv sync --frozen    # install exactly what uv.lock says, never update it
```

`backend` itself is installed into the environment as an editable package, so
`import backend` works from anywhere using that environment.

Run commands within the environment:

- `uv run python` for a REPL
- `uv run psql` to connect to the database (needs `psql` installed)
- `uv run uvicorn backend.app.main:app --host localhost --port 8888` for the API
  server
- or activate it with `source .venv/bin/activate`, then move to `../etl` to run
  snakemake and still import database connection and model classes from this
  package

Managing dependencies:

```bash
uv add some-package            # add a runtime dependency
uv add --dev some-package      # add a development dependency
uv remove some-package
uv lock --upgrade-package fastapi   # upgrade one package within its constraints
```

## Server setup

On the server, create the environment once, then sync it from the lockfile
after each deploy (`deploy/deploy.sh` copies `pyproject.toml`, `uv.lock` and the
package, then runs this):

```bash
cd /var/www/backend
uv venv --python 3.10 .venv      # first time only
uv sync --frozen --no-dev
sudo systemctl restart backend
```

The `backend.service` systemd unit runs `/var/www/backend/.venv/bin/gunicorn`.

## Environment variables

- use `.env` to define environment variables, `uv run --env-file .env ...` will
  load them
- use [`PG*`](https://www.postgresql.org/docs/current/libpq-envars.html) to
  define database connection details. See `.env.example` for an example
