FROM python:3.10

COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/

WORKDIR /code

ENV UV_COMPILE_BYTECODE=1 UV_LINK_MODE=copy

# install dependencies first, for layer caching
COPY ./pyproject.toml ./uv.lock /code/
RUN uv sync --frozen --no-dev --no-install-project

COPY ./backend /code/backend
RUN uv sync --frozen --no-dev

ENV PATH="/code/.venv/bin:$PATH"

CMD ["uvicorn", "backend.app.main:app", "--host", "0.0.0.0", "--port", "80"]

# If running behind a proxy like Nginx or Traefik add --proxy-headers
# CMD ["uvicorn", "backend.app.main:app", "--host", "0.0.0.0", "--port", "80", "--proxy-headers"]
