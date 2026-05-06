# ─────────────────────────────────────────────
# RNA-Seq Analysis Container
# Author: Alex Foxton
# ─────────────────────────────────────────────
FROM python:3.11-slim

LABEL maintainer="Alex Foxton <asfoxton97@gmail.com>"
LABEL description="RNA-seq differential expression analysis environment"
LABEL version="1.0.0"

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    gcc \
    g++ \
    && rm -rf /var/lib/apt/lists/*

# Python dependencies
COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

# Copy analysis scripts
WORKDIR /pipeline
COPY analysis/ /pipeline/analysis/
COPY config/   /pipeline/config/

# Default entrypoint
ENTRYPOINT ["python3", "/pipeline/analysis/differential_expression.py"]
