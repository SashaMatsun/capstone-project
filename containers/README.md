# Containers

This directory contains two recipes for the project's locked `pipeline`
software environment:

- `Dockerfile` installs an environment from `pixi.toml` and `pixi.lock`, then
  copies it into an Ubuntu runtime image;
- `apptainer.def` converts the published Docker image into an Apptainer image
  suitable for Linux clusters.

The container holds the software environment. At runtime, the repository is
mounted at `/work`, allowing the same image to execute the checked-out analysis
code and write results back to the host. Complete build and run commands are in
the main `README.md`.
