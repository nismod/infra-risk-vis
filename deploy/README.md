# Deploy

The site can run on a single Linux virtual machine, with access to a PostgresSQL
database.

The virtual machine runs several processes:
- Nginx reverse proxy and static file server, receives requests from the web,
  terminates SSL connections and handles basic authentication.
- Frontend React application, built using node and npm. On the server this is
  built into static files (HTML/JS/CSS).
- Vector tileserver, tileserver-gl-light, depends on nodejs
- Raster tileserver, terracotta, depends on gunicorn and Python

The frontend application source code is held in
[this repository](https://github.com/nismod/infra-risk-vis/) and this guide
assumes that it is built using node and npm locally on a development machine.
It would be possible to build directly on the server in a working directory.

To build and deploy the site:

- provision a server and database
- configure the server
- build and upload frontend, data and config

Server provision (and related DNS/access configuration) for AWS can be run using
[terraform](https://www.terraform.io/).

The scripts and configuration referenced below could be adapted to set up a
virtual machine or server in other environments, the AWS-specific elements are
all used to manage DNS and access.

Install the
[AWS CLI](https://docs.aws.amazon.com/cli/latest/userguide/cli-chap-install.html)
then run:

```bash
aws configure   # one-off to set your AWS credentials
```

Install [terraform](https://www.terraform.io/) then run:

```bash
terraform init  # one-off to fetch provider from terraform registry
terraform plan  # to see what actions will be taken in detail
terraform apply # rerun after any change to main.tf
```

`provision.sh` contains installation instructions for an Ubuntu 20.04 server to
install NGINX, setup SSL using CertBot, install node, uv and set up swap. The vector tileserver is installed by `deploy.sh`
(see below)

Create a password file for HTTP Basic Authentication:

```bash
sudo touch /etc/nginx/.htpasswd
```

Add a user to the password file (will prompt for password):

```bash
sudo htpasswd -B /etc/nginx/.htpasswd new-username
```

Configure terracotta to run under gunicorn:

```bash
sudo chown :www-data /var/www/tileserver/raster/terracotta.sock
sudo -u www-data curl --unix-socket /var/www/tileserver/raster/terracotta.sock http
```

Transfer tileserver raster data to the server, then ingest to terracotta:

```bash
terracotta ingest \
    "/var/www/tileserver/raster/data/{type}__rp_{rp}__rcp_{rcp}__epoch_{epoch}.tif" \
    -o "/var/www/tileserver/raster/terracotta.sqlite"
```

`config/` directory contains:

- nginx config to serve frontend assets directly and proxy tile requests to the
  tileserver
- systemd service config to run the vector and raster tileservers as services

The vector tileserver (`tileserver-gl-light`) is installed locally into
`tileserver/vector/app` (versions pinned in its `package-lock.json`) and synced
to `/var/www/tileserver/vector/app`, because `npm install` runs out of memory on
the server. The local machine must be linux-x64 and use the same node version as
the server (`.nvmrc`), and `sqlite3` must install a prebuilt binary rather than
compile from source. `provision.sh` also sets up 4GB of swap.

`deploy.sh` builds the frontend for deployment, uploads the build directory,
data and tileserver config to a server, and restarts the tileservers. It assumes
that whoever runs the script has ssh/public key access to the server.

## Deploy update

Usually this involves running `deploy.sh` and that will be sufficient.

If you need to run the raster tileserver without using systemd service.
(I got into enviromnent management difficulties with rasterio and
ended up with a micromamba environment that I don't know how to activate
from systemd context).

```bash
# find any nohup services already running - kill the top PID and check again
lsof | grep nohup.out

# activate and run
micromamba activate raster
nohup bash run_terracotta.sh &
# ensure nginx can access the socket
sudo chown :www-data /var/www/tileserver/raster/terracotta.sock
```


## Deploy backend

Initial setup

```bash
# System libraries for building rasterio and psycopg2
sudo add-apt-repository ppa:ubuntugis/ubuntugis-unstable
sudo apt update
sudo apt install gdal-bin libgdal-dev libpq-dev

# Install uv (https://docs.astral.sh/uv/)
curl -LsSf https://astral.sh/uv/install.sh | sh

# Create backend working directory and virtual environment
# (uv downloads Python 3.10 if not installed)
sudo mkdir -p /var/www/backend
sudo chown -R :ubuntu /var/www/backend/
sudo chmod -R 775 /var/www/backend/
uv venv --python 3.10 /var/www/backend/.venv

# Create backend service
sudo touch /etc/systemd/system/backend.service
# edit or copy from ./config/etc/systemd/system/backend.service
# (ExecStart runs /var/www/backend/.venv/bin/gunicorn)
```

The raster tileserver (terracotta) has its own venv, created by `provision.sh`
at `/var/www/tileserver/raster/.venv`, which `terracotta.service` uses.

Copy secret `PG*` variables for connection to database in EnvironmentFile as
configured in backend.service `/var/www/backend/.env.prod`, something like:

```conf
PGDATABASE=jamaica
PGUSER=docker
PGPASSWORD=docker
PGHOST=localhost
```

Run `deploy.sh` locally to copy over the backend package, `pyproject.toml` and
`uv.lock`, then install the locked packages into the server venv with
`uv sync --frozen --no-dev` and restart the service.

```bash
# Check status
systemctl status backend
journalctl -u backend
```

To restart:

```bash
# restart the service
sudo systemctl restart backend
# check nginx can access the socket
sudo chown :www-data /var/www/backend/backend.sock
```

Testing database connection on server:

```bash
cd /var/www/backend/
set -a
source .env.prod
set +a
# if needed: sudo apt install postgresql-client
psql
```
