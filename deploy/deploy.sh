#!/usr/bin/env bash
set -e
set -x

#
# Deploy app
#
BASEDIR=$(dirname $0)

pushd $BASEDIR/..

echo "Running in ${pwd}"

# CRA only inlines REACT_APP_* vars at build time and does not read .env.prod,
# so pass the CARTO key through explicitly (without exporting the DB credentials).
CARTO_KEY=$(grep '^REACT_APP_CARTO_API_KEY=' .env.prod | cut -d= -f2-)
if [ -z "$CARTO_KEY" ]; then
  echo "REACT_APP_CARTO_API_KEY missing from .env.prod" >&2
  exit 1
fi
REACT_APP_CARTO_API_KEY="$CARTO_KEY" npm run build

# built files for frontend
rsync -rvz build/ east-africa:/var/www/html

# vector
rsync -rvz tileserver/vector/data/ east-africa:/var/www/tileserver/vector/data
rsync -rvz tileserver/vector/fonts/ east-africa:/var/www/tileserver/vector/fonts
rsync -rvz tileserver/vector/config.json east-africa:/var/www/tileserver/vector

# raster
rsync -rvz tileserver/raster/data/ east-africa:/var/www/tileserver/raster/data
rsync -rvz tileserver/raster/config.toml east-africa:/var/www/tileserver/raster

# backend
rsync -rvz backend/backend/ east-africa:/var/www/backend/backend
rsync -rvz backend/pyproject.toml backend/uv.lock backend/.python-version east-africa:/var/www/backend/

# sync backend virtual environment from lockfile
ssh east-africa 'cd /var/www/backend && ~/.local/bin/uv sync --frozen --no-dev'
# restart backend
ssh east-africa 'sudo service backend restart'
ssh east-africa 'sudo chown :www-data /var/www/backend/backend.sock'

# restart raster tileserver
ssh east-africa 'sudo service terracotta restart'
ssh east-africa 'sudo chown :www-data /var/www/tileserver/raster/terracotta.sock'

# restart vector tileserver
ssh east-africa 'sudo service tileservergl restart'

popd
