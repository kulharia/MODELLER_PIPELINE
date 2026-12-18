# syntax=docker/dockerfile:1.7

FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
ARG PROMOD3_PREFIX

RUN echo '[BUILD 1/6] Installing operating-system tools: BLAST+, MAFFT, DSSP, Docker client, Python' \
    && apt-get update \
    && apt-get install -y --no-install-recommends \
       ca-certificates docker.io dssp libglib2.0-0 mafft ncbi-blast+ \
       python3 python3-pip python3-venv \
    && rm -rf /var/lib/apt/lists/* \
    && echo '[BUILD 1/6] COMPLETE'

WORKDIR /pipeline

COPY requirements.txt /tmp/pipeline-requirements.txt
RUN echo '[BUILD 2/6] Creating the isolated Python environment' \
    && python3 -m venv /opt/pipeline-venv \
    && /opt/pipeline-venv/bin/pip install --no-cache-dir --upgrade pip setuptools wheel \
    && echo '[BUILD 2/6] COMPLETE'

RUN echo '[BUILD 3/6] Installing pipeline Python libraries' \
    && /opt/pipeline-venv/bin/pip install --no-cache-dir -r /tmp/pipeline-requirements.txt \
    && echo '[BUILD 3/6] COMPLETE'

# The named build context is the user's existing licensed MODELLER installation.
# Its personal licence key is supplied only when a container runs.
COPY --from=promod3 / ${PROMOD3_PREFIX}/
RUN --mount=type=bind,from=modeller,target=/tmp/modeller-runtime \
    mkdir -p /opt/modeller \
    && cp -a /tmp/modeller-runtime /opt/modeller/usr \
    && echo '[BUILD 4/6] Installing the existing licensed MODELLER 10.8 runtime' \
    && ln -sf /opt/modeller/usr/lib/libmodeller.so.14 \
       /opt/modeller/usr/lib/modeller10.8/lib/x86_64-intel8/libmodeller.so.14 \
    && ln -sf python3.3/_modeller.so \
       /opt/modeller/usr/lib/modeller10.8/lib/x86_64-intel8/_modeller.so \
    && sed -i 's|^install_dir = .*|install_dir = r"/opt/modeller/usr/lib/modeller10.8"|' \
       /opt/modeller/usr/lib/modeller10.8/modlib/modeller/config.py \
    && sed -i '/^license = /c\import os\nlicense = os.environ.get("KEY_MODELLER", "")' \
       /opt/modeller/usr/lib/modeller10.8/modlib/modeller/config.py \
    && echo '[BUILD 4/6] COMPLETE'

COPY main.py config.docker.yaml pytest.ini /pipeline/
COPY automated_homology_modeller/ /pipeline/automated_homology_modeller/
COPY docker/ /pipeline/docker/
COPY tests/ /pipeline/tests/
RUN echo '[BUILD 5/6] Installing container launch helpers' \
    && chmod +x /pipeline/docker/entrypoint.sh /pipeline/docker/modeller-python \
    && echo '[BUILD 5/6] COMPLETE'

ENV PATH="/opt/pipeline-venv/bin:${PROMOD3_PREFIX}/bin:${PATH}" \
    PYTHONUNBUFFERED=1

RUN echo '[BUILD 6/6] Verifying installed commands and Python imports' \
    && blastp -version \
    && mafft --version \
    && mkdssp --version \
    && pm build-sidechains -h >/dev/null \
    && python -c 'import Bio, yaml, numpy, scipy, pandas, jinja2, psutil, openmm, pdbfixer, matplotlib; print("Python libraries: OK")' \
    && echo '[BUILD 6/6] COMPLETE - image is ready'

ENTRYPOINT ["/pipeline/docker/entrypoint.sh"]
CMD ["--help"]
