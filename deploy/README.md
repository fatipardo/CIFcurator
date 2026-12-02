# Running the CIFcurator server on a cloud server

Everything needed to put the CIFcurator server (`../server/`) on a small rented Linux server, with
HTTPS, so that other people can use it from their web browser:

| File | What it is |
| --- | --- |
| `Dockerfile` | The image: Python, Biopython, numpy, pandas, MMseqs2 and MUSCLE (from `environment-server.yml`), and the CIFcurator code |
| `environment-server.yml` | The conda packages of the image (same versions as `../environment.yml`) |
| `docker-compose.yml` | Runs the server and Caddy (HTTPS) together; settings come from `.env` |
| `Caddyfile` | Caddy gets the HTTPS certificate by itself and passes the requests to the server |
| `.env.example` | Settings: address, limits per job, extra server options. `setup.sh` copies it to `.env` |
| `setup.sh` | Run once on a new server: installs Docker, firewall, security updates, swap, then starts everything |
| `update.sh` | Run after changing the code: rebuilds and restarts (jobs are kept) |
| `Dockerfile.dockerignore` | What is not sent to the image build (jobs, PDB sequence file, test cache, notebooks) |

The code itself is not in these files: changing the code only needs `update.sh`. Edit these files
only for a new dependency (a line in `environment-server.yml`) or a new server option (`.env`).

## 1. Rent a server

## 2. Put the code on the server

Either clone it from GitHub (if the server code is on a branch there):

```bash
git clone -b <branch> https://github.com/fatipardo/CIFcurator.git /opt/CIFcurator
```

## 3. Start it

```bash
cd /opt/CIFcurator/deploy
sudo bash setup.sh
```

It takes about 5-10 minutes the first time (installing the conda packages). At the end it prints the
address, sslip.io turns the IP address into a name, so the
server gets a real HTTPS certificate without buying a domain. The first job also downloads the PDB
sequence file (about 400 MB, once a week).

## Settings (`.env`)

| Setting | Default | Meaning |
| --- | --- | --- |
| `SITE_ADDRESS`, `PUBLIC_URL` | from the IP address | the server's address (a domain name later, e.g. `cifcurator.stanford.edu`) |
| `RETENTION_DAYS` | 7 | jobs are deleted this many days after they end |
| `MAX_ENTRIES` | 400 | a keyword that matches more PDB entries is refused before anything is downloaded |
| `MAX_CSM` | 200 | at most this many computed models (AlphaFold DB) per job |
| `JOB_TIMEOUT_HOURS` | 2 | a job still running after this many hours is stopped |
| `MEM_LIMIT` | 13g | memory of the CIFcurator container: a runaway job is killed, not the server |
| `SMTP_PASSWORD` | (none) | password of the email account (for Gmail an App Password), passed to the server as `CIFCURATOR_SMTP_PASSWORD` |
| `EXTRA_ARGS` | (none) | other server options, e.g. `--show-recent-jobs` (list of everybody's jobs: fine among colleagues) or the email options `--smtp-host ... --mail-from ...` |

After editing `.env`: `docker compose up -d`.

## After changing the code

Get the new code on the server (`git pull` in `/opt/CIFcurator`, or the same `rsync` as above), then:

```bash
cd /opt/CIFcurator/deploy
bash update.sh
```

A job that is queued or running when the server restarts fails, so `update.sh` stops if there is one
(`bash update.sh --force` to restart anyway). Jobs, results and the PDB sequence file are kept (Docker
volume `cifcurator-data`). A new Python package or tool: add it to `environment-server.yml`, then
`update.sh`.

## Everyday commands (in `deploy/`)

```bash
docker compose ps                    # is it running?
docker compose logs -f cifcurator    # server log (jobs, emails)
docker compose logs -f caddy         # HTTPS / certificate problems
docker compose restart cifcurator
docker compose down                  # stop (jobs and certificate kept)
df -h /; free -h                     # disk and memory
```

The jobs are in the volume: `docker compose exec cifcurator ls /data/jobs`.


