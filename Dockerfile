# Reproducible environment for the Rap1 RNA-seq pipeline.
# Everything a reviewer needs is baked in: salmon + all Python tools.
#
#   docker build -t rnaseq-rap1 .
#   docker run --rm -v "$PWD":/work -w /work rnaseq-rap1 ./run_all.sh
#
FROM python:3.11-slim

ARG SALMON_VERSION=1.10.0

# System libs salmon's prebuilt binary needs at runtime
RUN apt-get update && apt-get install -y --no-install-recommends \
        curl ca-certificates procps bc \
    && rm -rf /var/lib/apt/lists/*

# Install salmon from the official static release
RUN curl -sL \
      "https://github.com/COMBINE-lab/salmon/releases/download/v${SALMON_VERSION}/salmon-${SALMON_VERSION}_linux_x86_64.tar.gz" \
      -o /tmp/salmon.tar.gz \
    && tar xzf /tmp/salmon.tar.gz -C /opt \
    && ln -s /opt/salmon-latest_linux_x86_64/bin/salmon /usr/local/bin/salmon \
    && rm /tmp/salmon.tar.gz \
    && salmon --version

# Python dependencies
COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt

# The pipeline expects salmon on PATH (already symlinked above). When running
# inside the container the local tools/ copy is not needed.
ENV PATH="/usr/local/bin:${PATH}"

WORKDIR /work
CMD ["bash", "run_all.sh"]
