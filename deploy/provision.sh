#!/usr/bin/env bash

#
# Provision virtual machine
# - assuming OS is Ubuntu 20.04 LTS
#

# Swap in case of overload
sudo fallocate -l 2G /swapfile
sudo chmod 600 /swapfile
sudo mkswap /swapfile
sudo swapon /swapfile
echo '/swapfile none swap sw 0 0' | sudo tee -a /etc/fstab

# Install apt packages (NGINX, build requirements, GDAL)
sudo apt-get update
sudo apt-get install -y \
  nginx \
  software-properties-common \
  build-essential \
  gdal-bin \
  libgdal-dev \
  apache2-utils \
  libpq-dev

# Set up SSL
sudo snap install core
sudo snap refresh core
sudo snap install --classic certbot
sudo ln -s /snap/bin/certbot /usr/bin/certbot

# TODO - this is interactive, prompts for email, agreement, domain
sudo certbot certonly --nginx

# Install node
NODE_VERSION=v26.15.0
DISTRO=linux-x64

wget -nc https://nodejs.org/dist/$NODE_VERSION/node-$NODE_VERSION-$DISTRO.tar.xz

sudo mkdir /usr/local/lib/node
sudo tar xf node-$NODE_VERSION-$DISTRO.tar.xz -C /usr/local/lib/node
rm node-$NODE_VERSION-$DISTRO.tar.xz

sudo mv /usr/local/lib/node/node-$NODE_VERSION-$DISTRO /usr/local/lib/node/node-$NODE_VERSION
sudo ln -s /usr/local/lib/node/node-$NODE_VERSION/bin/node /usr/bin/node
sudo ln -s /usr/local/lib/node/node-$NODE_VERSION/bin/npm /usr/bin/npm
sudo ln -s /usr/local/lib/node/node-$NODE_VERSION/bin/npx /usr/bin/npx

sudo chown :ubuntu /usr/local/lib/node/node-$NODE_VERSION/lib/node_modules/
sudo chmod 775 /usr/local/lib/node/node-$NODE_VERSION/lib/node_modules/
sudo chown :ubuntu /usr/local/lib/node/node-$NODE_VERSION/bin/
sudo chmod 775 /usr/local/lib/node/node-$NODE_VERSION/bin/

# node-gyp finds python via the PYTHON env var (npm no longer has a `python` config)
echo 'export PYTHON=/usr/bin/python3' >> ~/.profile
export PYTHON=/usr/bin/python3

# Install vector tileserver
npm i -g tileserver-gl-light

# Install uv, to manage python environments
curl -LsSf https://astral.sh/uv/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"

# Install raster tileserver into its own virtual environment
sudo mkdir -p /var/www/tileserver/raster
sudo chown -R :ubuntu /var/www/tileserver
sudo chmod -R 775 /var/www/tileserver
uv venv --python 3.10 /var/www/tileserver/raster/.venv
# cython must be available first to build dependencies
uv pip install --python /var/www/tileserver/raster/.venv/bin/python cython numpy
uv pip install --python /var/www/tileserver/raster/.venv/bin/python \
  --no-binary rasterio rasterio==1.3.2
uv pip install --python /var/www/tileserver/raster/.venv/bin/python \
  gunicorn "terracotta[recommended]"

# Create backend virtual environment (packages are installed by deploy.sh)
sudo mkdir -p /var/www/backend
sudo chown -R :ubuntu /var/www/backend
sudo chmod -R 775 /var/www/backend
uv venv --python 3.10 /var/www/backend/.venv

sudo mkdir -p /var/www/tileserver/raster/data
sudo mkdir -p /var/www/tileserver/vector/data
sudo chown -R :ubuntu /var/www/
sudo chmod 775 /var/www/html/
sudo chmod 664 /var/www/html/*.html
sudo chmod -R  775 /var/www/tileserver/
