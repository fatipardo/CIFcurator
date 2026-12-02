#!/bin/bash
# Run once on a fresh Ubuntu 24.04 server, from this folder:  sudo bash setup.sh [ADDRESS]
# ADDRESS: the host name of the server (e.g. cifcurator.stanford.edu, whose DNS record points to it),
# or its public IP address. Without it, the public IP address is looked up (see below).
# Installs Docker (from Ubuntu's own packages; buildx so that Dockerfile.dockerignore is used),
# opens only SSH, HTTP and HTTPS, turns on automatic security updates, adds swap, writes .env (if
# missing) and starts CIFcurator + Caddy.
set -euo pipefail
cd "$(dirname "$0")"
[ "$(id -u)" = 0 ] || { echo "Run as root: sudo bash setup.sh"; exit 1; }

apt-get update
DEBIAN_FRONTEND=noninteractive apt-get install -y docker.io docker-compose-v2 docker-buildx ufw unattended-upgrades git curl
systemctl enable --now docker
dpkg-reconfigure -f noninteractive unattended-upgrades

# Firewall: SSH, HTTP (certificate check + redirect) and HTTPS only
ufw allow OpenSSH
ufw allow 80/tcp
ufw allow 443/tcp
ufw --force enable

# 4 GB of swap, so that a large job slows down instead of being killed when memory runs out
if ! swapon --show | grep -q /swapfile; then
    fallocate -l 4G /swapfile && chmod 600 /swapfile && mkswap /swapfile && swapon /swapfile
    grep -q '^/swapfile' /etc/fstab || echo '/swapfile none swap sw 0 0' >> /etc/fstab
fi

# Settings: the address given, or one made from the server's public IP address (203.0.113.7 ->
# 203-0-113-7.sslip.io). The address of the network interface is not used: on most cloud VMs (Google
# Cloud, AWS, Azure) it is a private address behind NAT, which nobody outside can reach.
is_ip() { [[ "$1" =~ ^[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+$ ]]; }
if [ ! -f .env ]; then
    name="${1:-}"
    if [ -z "$name" ]; then
        name=$(curl -fsS --max-time 10 https://checkip.amazonaws.com | tr -d '[:space:]') || name=
        if ! is_ip "$name"; then
            echo "Could not find the public IP address of this server. Give it, or the server's host name:"
            echo "  sudo bash setup.sh 203.0.113.7    or    sudo bash setup.sh cifcurator.example.org"
            exit 1
        fi
        echo "Public IP address of this server: $name (if this is wrong: rm .env; sudo bash setup.sh ADDRESS)"
    fi
    if is_ip "$name"; then
        name="${name//./-}.sslip.io"
    fi
    sed -e "s|^SITE_ADDRESS=.*|SITE_ADDRESS=$name|" -e "s|^PUBLIC_URL=.*|PUBLIC_URL=https://$name|" .env.example > .env
    echo "Wrote .env for https://$name (edit it to change the limits or the address)"
fi
if [ -d ../.git ]; then
    sed -i "s|^CIFCURATOR_COMMIT=.*|CIFCURATOR_COMMIT=$(git -C .. describe --always --dirty)|" .env
fi

docker compose up -d --build
echo
echo "CIFcurator is starting at $(grep '^PUBLIC_URL=' .env | cut -d= -f2-)"
echo "The HTTPS certificate takes a minute the first time. Logs: docker compose logs -f"
