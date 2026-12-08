# resegmentation-nf container: Cellpose 3.1.0 + the pinned stack the evaluation script was developed with
# (Python 3.10, torch 2.5.1 / CUDA 12.4, the PyPI Linux wheel). The CUDA runtime ships inside the torch wheel, so only the NVIDIA
# driver on the host (plus nvidia-container-toolkit) is needed. Models and run data are NOT baked in:
# they are mounted/staged at run time.
FROM python:3.10-slim-bookworm

# procps: Nextflow needs `ps` for task metrics. libgl1/libglib2.0-0: runtime libs some image packages import.
RUN apt-get update \
    && apt-get install -y --no-install-recommends bash procps libgl1 libglib2.0-0 ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Optional: extra CA certificate(s) (*.crt) for networks that inspect HTTPS (e.g. a corporate proxy).
# Drop them in docker/certs/ before building; the folder is gitignored and may be empty.
COPY docker/certs/ /usr/local/share/ca-certificates/extra/
RUN update-ca-certificates
ENV PIP_CERT=/etc/ssl/certs/ca-certificates.crt     SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt     REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt

RUN pip install --no-cache-dir torch==2.5.1

RUN pip install --no-cache-dir \
    cellpose==3.1.0 \
    numpy==1.26.4 \
    pandas==2.3.3 \
    pyarrow==18.1.0 \
    scipy==1.15.3 \
    scikit-image==0.25.2 \
    tifffile==2025.5.10 \
    matplotlib==3.10.9 \
    seaborn==0.13.2

# Cellpose-SAM (cpsam_v2) needs Cellpose v4, which cannot be installed next to the v3 package above (both are named
# `cellpose`, with different APIs). It gets its own virtualenv; the evaluation script runs it as a worker process
# (bin/evaluate_segmentation_models.py --cpsam-worker) through CPSAM_PYTHON. The venv reuses the torch / numpy installed above through
# --system-site-packages (same pins, so the same NVIDIA driver is enough, and torch is not downloaded twice); only
# Cellpose v4 is installed inside it, and it shadows the v3 package of the main environment there.
# The cpsam_v2 weights are not baked in: put the file in the models folder (like the other models).
RUN python -m venv --system-site-packages /opt/cpsam-venv \
    && /opt/cpsam-venv/bin/pip install --no-cache-dir cellpose==4.2.1.1 numpy==1.26.4
ENV CPSAM_PYTHON=/opt/cpsam-venv/bin/python

ENV MPLBACKEND=Agg \
    PYTHONUNBUFFERED=1

WORKDIR /work
