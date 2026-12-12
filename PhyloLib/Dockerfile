FROM eclipse-temurin:21-jre-alpine

WORKDIR /app

# bash and procps (ps) let Nextflow run tasks in this image and measure them
RUN apk add --no-cache bash procps

COPY build/libs/PhyloLib-1.0.0.jar /app/phylolib.jar
COPY docker/phylolib /usr/local/bin/phylolib

RUN chmod +x /usr/local/bin/phylolib

CMD ["phylolib", "help"]
