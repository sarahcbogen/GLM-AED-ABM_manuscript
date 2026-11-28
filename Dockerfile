FROM rocker/geospatial:4.6.1

RUN apt-get update && apt-get install -y --no-install-recommends \
    debhelper \
    fakeroot \
    libgd-dev \
    libmagick++-dev \
    && rm -rf /var/lib/apt/lists/*

CMD ["/bin/bash"]
