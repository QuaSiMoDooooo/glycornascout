# syntax=docker/dockerfile:1.7

FROM mambaorg/micromamba:1.5.10 AS micromamba

FROM ubuntu:24.04 AS wheel-builder

ARG DEBIAN_FRONTEND=noninteractive
ARG PACKAGE_VERSION=0.1.1
ARG EXPECTED_WHEEL_SHA256=2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475
ARG PIP_PROXY=

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates \
        python3 \
        python3-venv \
    && rm -rf /var/lib/apt/lists/*

RUN if [ -n "${PIP_PROXY}" ]; then \
        export http_proxy="${PIP_PROXY}" https_proxy="${PIP_PROXY}" \
            HTTP_PROXY="${PIP_PROXY}" HTTPS_PROXY="${PIP_PROXY}"; \
    fi; \
    python3 -m venv /opt/build-venv \
    && /opt/build-venv/bin/pip install --no-cache-dir --upgrade pip build

WORKDIR /src
COPY . /src

RUN if [ -n "${PIP_PROXY}" ]; then \
        export http_proxy="${PIP_PROXY}" https_proxy="${PIP_PROXY}" \
            HTTP_PROXY="${PIP_PROXY}" HTTPS_PROXY="${PIP_PROXY}"; \
    fi; \
    /opt/build-venv/bin/python -m build --wheel --outdir /wheelhouse /src \
    && PACKAGE_VERSION="${PACKAGE_VERSION}" EXPECTED_WHEEL_SHA256="${EXPECTED_WHEEL_SHA256}" python3 - <<'PY'
from __future__ import annotations

import hashlib
import os
from pathlib import Path
from zipfile import ZipFile

expected = os.environ["PACKAGE_VERSION"]
expected_sha256 = os.environ["EXPECTED_WHEEL_SHA256"]
wheels = sorted(Path("/wheelhouse").glob("glycornascout-*.whl"))
assert len(wheels) == 1, wheels
wheel = wheels[0]
actual_sha256 = hashlib.sha256(wheel.read_bytes()).hexdigest()
assert actual_sha256 == expected_sha256, (actual_sha256, expected_sha256)
with ZipFile(wheel) as archive:
    metadata_names = [name for name in archive.namelist() if name.endswith(".dist-info/METADATA")]
    assert len(metadata_names) == 1, metadata_names
    fields = {}
    for line in archive.read(metadata_names[0]).decode("utf-8").splitlines():
        if line.startswith(("Name:", "Version:", "Requires-Python:")):
            key, value = line.split(":", 1)
            fields[key] = value.strip()
assert fields == {
    "Name": "glycornascout",
    "Version": expected,
    "Requires-Python": "<3.14,>=3.11",
}, fields
print(f"Built source wheel: {wheel.name} sha256={actual_sha256}")
PY

FROM ubuntu:24.04 AS runtime

ARG DEBIAN_FRONTEND=noninteractive
ARG PACKAGE_VERSION=0.1.1
ARG PIP_PROXY=
ARG BOOTSTRAP_PROXY=

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates \
        curl \
        git \
        procps \
        python3 \
        python3-venv \
    && rm -rf /var/lib/apt/lists/*

COPY --from=micromamba /bin/micromamba /usr/local/bin/micromamba
COPY --from=wheel-builder /wheelhouse/glycornascout-${PACKAGE_VERSION}-*.whl /tmp/wheelhouse/

RUN PACKAGE_VERSION="${PACKAGE_VERSION}" python3 - <<'PY'
from __future__ import annotations

import os
from pathlib import Path

expected = os.environ["PACKAGE_VERSION"]
wheel = sorted(Path("/tmp/wheelhouse").glob(f"glycornascout-{expected}-*.whl"))
assert len(wheel) == 1, wheel
wheel = wheel[0]
assert wheel.name == f"glycornascout-{expected}-py3-none-manylinux_2_39_x86_64.whl", wheel.name
PY

RUN if [ -n "${PIP_PROXY}" ]; then \
        export http_proxy="${PIP_PROXY}" https_proxy="${PIP_PROXY}" \
            HTTP_PROXY="${PIP_PROXY}" HTTPS_PROXY="${PIP_PROXY}"; \
    fi; \
    python3 -m venv /opt/glycornascout-venv \
    && /opt/glycornascout-venv/bin/pip install --no-cache-dir --upgrade pip \
    && /opt/glycornascout-venv/bin/pip install --no-cache-dir /tmp/wheelhouse/glycornascout-${PACKAGE_VERSION}-*.whl \
    && ln -s /opt/glycornascout-venv/bin/glycornascout /usr/local/bin/glycornascout \
    && PACKAGE_VERSION="${PACKAGE_VERSION}" /opt/glycornascout-venv/bin/python - <<'PY'
from __future__ import annotations

import importlib.metadata
import os
from pathlib import Path

import glycornascout

expected = os.environ["PACKAGE_VERSION"]
assert importlib.metadata.version("glycornascout") == expected
assert Path(glycornascout.__file__).resolve().is_relative_to(Path("/opt/glycornascout-venv").resolve())
print("Installed package:", Path(glycornascout.__file__).resolve())
PY

RUN rm -rf /tmp/wheelhouse

RUN useradd --system --create-home --uid 10001 --shell /bin/bash glycornascout \
    && install -d -o glycornascout -g glycornascout \
        /home/glycornascout/.local/share \
        /home/glycornascout/.cache/glycornascout \
        /home/glycornascout/.cache/matplotlib \
        /data \
        /work

ENV HOME=/home/glycornascout \
    GLYCORNASCOUT_TOOL_PREFIX=/home/glycornascout/.local/share/glycornascout \
    GLYCORNASCOUT_HOME=/home/glycornascout/.cache/glycornascout \
    MPLCONFIGDIR=/home/glycornascout/.cache/matplotlib \
    MAMBA_EXTRACT_THREADS=4 \
    PATH=/opt/glycornascout-venv/bin:/usr/local/bin:/usr/bin:/bin \
    PYTHONUNBUFFERED=1

USER 10001:10001
WORKDIR /work

RUN if [ -n "${BOOTSTRAP_PROXY}" ]; then \
        export http_proxy="${BOOTSTRAP_PROXY}" https_proxy="${BOOTSTRAP_PROXY}" \
            HTTP_PROXY="${BOOTSTRAP_PROXY}" HTTPS_PROXY="${BOOTSTRAP_PROXY}"; \
    fi; \
    MAMBA_ROOT_PREFIX=/tmp/micromamba glycornascout bootstrap --execute \
    && rm -rf /tmp/micromamba \
    && glycornascout doctor --json > /tmp/doctor.json

COPY --chmod=0444 THIRD_PARTY_NOTICES.md /usr/local/share/glycornascout/THIRD_PARTY_NOTICES.md
COPY --chmod=0444 docker/package-baseline.json /usr/local/share/glycornascout/package-baseline.json
COPY --chmod=0555 docker/container_inventory.py /usr/local/lib/glycornascout/container_inventory.py
COPY --chmod=0555 docker/verify_installed_wheel.py /usr/local/lib/glycornascout/verify_installed_wheel.py
COPY --chmod=0555 docker/verify_container.py /usr/local/lib/glycornascout/verify_container.py

ARG PACKAGE_COMMIT=19bd7e24d3d215db6e266361413a5a1da710d702
ARG IMAGE_REVISION=19bd7e24d3d215db6e266361413a5a1da710d702

RUN /opt/glycornascout-venv/bin/python /usr/local/lib/glycornascout/container_inventory.py \
        --doctor /tmp/doctor.json \
        --output /home/glycornascout/.local/share/glycornascout-container-manifest.json \
        --package-version "${PACKAGE_VERSION}" \
        --package-commit "${PACKAGE_COMMIT}" \
        --image-revision "${IMAGE_REVISION}" \
    && rm -f /tmp/doctor.json

LABEL org.opencontainers.image.title="GlycoRNAScout" \
      org.opencontainers.image.description="Reproducible glycoRNA identification, annotation and downstream analysis" \
      org.opencontainers.image.source="https://github.com/QuaSiMoDooooo/glycornascout" \
      org.opencontainers.image.url="https://github.com/QuaSiMoDooooo/glycornascout" \
      org.opencontainers.image.documentation="https://quasimodooooo.github.io/glycornascout/" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="${PACKAGE_VERSION}" \
      org.opencontainers.image.revision="${IMAGE_REVISION}" \
      org.glycornascout.package.version="${PACKAGE_VERSION}" \
      org.glycornascout.package.commit="${PACKAGE_COMMIT}" \
      org.glycornascout.wheel.baseline.sha256="2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475"

ENTRYPOINT ["glycornascout"]
CMD ["--help"]
