# GW in a container, to view data in a web browser or draw images without installing anything.
#
# Build, from the top folder of the repository:
#    docker build -f deps/Dockerfile -t gw .
# Open the link this prints in a web browser on the same computer, or see docs/guide/sharing.md:
#    docker run --rm -it -p 8080:8080 -v /path/to/data:/data:ro gw ref.fa -b your.bam --serve-network
# For both kinds of processor:
#    docker buildx build --platform linux/amd64,linux/arm64 -f deps/Dockerfile -t NAME .

FROM ubuntu:24.04 AS build
RUN apt-get update && apt-get install -y --no-install-recommends \
        g++ make pkg-config curl ca-certificates \
        libhts-dev libglfw3-dev libcurl4-gnutls-dev libssl-dev libncurses-dev libfontconfig-dev libfreetype-dev \
        libjpeg-dev libpng-dev uuid-dev zlib1g-dev libgl-dev libegl-dev libgles-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /gw
COPY Makefile lib/viewer/*.pack ./
# Skia, and the web version of GW unless 'make viewer' or 'make prep' has put it in lib/viewer
RUN mkdir -p lib/viewer && (mv *.pack lib/viewer/ 2>/dev/null || true) && make prep && test -f lib/viewer/gw-viewer.pack
COPY lib/dear_imgui lib/dear_imgui
COPY lib/libBigWig lib/libBigWig
COPY include include
COPY src src
ARG JOBS=6
RUN make -j"$JOBS" && strip gw

FROM ubuntu:24.04
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates fonts-dejavu-core samtools tabix \
        libhts3t64 libglfw3 libcurl3t64-gnutls libssl3t64 libncurses6 libfontconfig1 libfreetype6 \
        libjpeg-turbo8 libpng16-16t64 libuuid1 zlib1g libx11-6 libgl1 libegl1 libgles2 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home gw && chmod 1777 /home/gw
# Also for docker run --user, with a user the image does not know
ENV HOME=/home/gw
COPY --from=build /gw/gw /usr/local/bin/gw
RUN ! ldd /usr/local/bin/gw | grep "not found"
USER gw
WORKDIR /data
EXPOSE 8080
ENTRYPOINT ["gw"]
CMD ["--help"]
