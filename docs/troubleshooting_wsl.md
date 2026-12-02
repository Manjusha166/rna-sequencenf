# Running this pipeline on WSL2

Notes from setting the project up on Windows 11 + WSL2 Ubuntu 22.04, on a laptop with 8 GB RAM.
Each entry is something that actually happened, not a theoretical warning.

## Environment

| | |
|---|---|
| Host | Windows 11, 8 GB RAM, 4 CPU threads |
| WSL | Ubuntu 22.04.4 LTS, WSL2 |
| Allocated to WSL | 4.8 GB RAM, 4 CPUs, 8 GB swap (via `.wslconfig`) |
| Docker | Engine 29.10.0, `overlayfs`, root dir `/var/lib/docker` |
| Repository | On the Windows D: drive, mounted at `/mnt/d` over 9p |

## Install Docker Engine, not Docker Desktop

The install script prints a recommendation to use Docker Desktop and waits 20 seconds before
continuing. **Ignore it and let the script proceed.** Pressing Ctrl+C during that pause aborts the
install.

Docker Desktop idles at roughly 2 GB of RAM and installs onto C:. On an 8 GB machine that leaves too
little for Salmon and DESeq2, and Engine is what servers and clusters run anyway.

```bash
curl -fsSL https://get.docker.com | sudo sh
sudo usermod -aG docker $USER
```

Then, **from Windows PowerShell** (not from inside Ubuntu, where the command does not exist):

```
wsl --shutdown
```

A full restart is what applies the new group membership; `newgrp` is not reliable here. If Ubuntu
suggests `sudo apt install wsl`, that is an unrelated package — do not install it.

## The daemon takes about 45 seconds to start

Immediately after WSL boots, `docker` commands fail with:

```
failed to connect to the docker API at unix:///var/run/docker.sock
```

This is not a broken install. `systemd` is still starting, and `systemctl is-system-running` reports
`starting`. The socket appears a few seconds later and the daemon finishes initialising at around
45 seconds. Scripts that run Docker right after a cold start should wait for it:

```bash
for i in $(seq 1 24); do
    docker info >/dev/null 2>&1 && break
    sleep 5
done
```

Harmless messages seen during startup, which can be ignored:

- `failed check for fsverity support` — the filesystem does not offer it.
- `Deleting nftables IPv4 rules ... Could not process rule` — startup cleanup of rules that do not
  exist yet.
- `Failed to start the systemd user session for 'manjus'` — printed on every non-login WSL command;
  it does not affect Docker or Nextflow.

## Keep container output owned by you

By default a container writes as root, leaving files in `work/` that cannot be deleted or edited
from WSL. The `docker` profile in `nextflow.config` prevents this:

```groovy
docker.runOptions = '-u $(id -u):$(id -g)'
```

Verified: a container run this way created a file owned by `manjus:manjus`.

Expect one side effect later. Some images (FastQC, R, MultiQC) then cannot write to `$HOME` or
`~/.cache`. Fix it per process rather than globally, with
`containerOptions '-e HOME=/tmp -e XDG_CACHE_HOME=/tmp'`.

## Keep the scratch directory off the Windows drive

`/mnt/d` is a 9p mount. Symlinks and hard links work, so Nextflow functions, but a `work/` directory
creates thousands of small files and 9p makes that slow. The repository stays on D:; the scratch
space does not. From `nextflow.config`:

```groovy
workDir = System.getenv('NXF_WORK') ?: "${System.getProperty('user.home')}/.nf-work/rna-sequencenf"
```

Raw sequencing data belongs in `~/data/`, never in the repository.

## Line endings

Scripts edited on Windows pick up CRLF endings, and a container then reads the shebang as
`/usr/bin/env Rscript\r`, failing with `No such file or directory`. `.gitattributes` forces LF on
every text file and was committed before any script existed.

## Memory

WSL has 4.8 GB and the Nextflow JVM wants roughly 1.5 GB of it, so tasks get a ceiling of about
3.5 GB, enforced in `conf/laptop.config`. Also set:

```bash
export NXF_OPTS='-Xms500M -Xmx1500M'
```

Without a cap on *concurrent* tasks as well as per-task memory, the local executor will start four
2 GB tasks at once and the OOM killer will take the Nextflow process with them.

## Reclaiming disk

Docker images and `work/` directories live inside the WSL virtual disk, which grows but never
shrinks on its own:

```bash
nextflow clean -f
docker system prune -f
```

Then, from PowerShell: `wsl --manage Ubuntu-22.04 --set-sparse true`.
