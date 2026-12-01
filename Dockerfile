FROM mambaorg/micromamba:1.5.10

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/glycornascout
RUN python -m pip install --no-cache-dir /opt/glycornascout

ENTRYPOINT ["glycornascout"]
CMD ["--help"]
