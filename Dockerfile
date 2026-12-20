FROM alpine:3.20 AS build
RUN apk add --no-cache build-base
WORKDIR /src
COPY native/Makefile native/veltrix.c native/veltrix_mcp.c ./
RUN make clean all CFLAGS="-O3 -std=c11 -D_POSIX_C_SOURCE=200809L -Wall -Wextra -Wno-unused-parameter -Wno-unused-function"

FROM alpine:3.20
RUN adduser -D -u 10001 veltrix
COPY --from=build /src/veltrix /usr/local/bin/veltrix
COPY --from=build /src/veltrix-mcp /usr/local/bin/veltrix-mcp
USER veltrix
WORKDIR /work
ENTRYPOINT ["veltrix"]
