# SPDX-FileCopyrightInfo: 
Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: 
GPL-3.0-or-later

# Readme for the dumux module Krach2025b
## Create a docker image from the provided Dockerfile
* if files were downloaded separately, no permissions are copied. Make all necessary scripts executable:
```bash
chmod +x docker_Krach2025b.sh
chmod +x install_Krach2025b.py
chmod +x setpermissions.sh
```
* build a docker image with the name `Krach2025b` from the docker file with running the command
```bash
docker build -f Dockerfile -t Krach2025b --no-cache .
```

## Next steps (Running docker container with image, ...)

You created the Docker image `Krach2025b`. Next steps:

* **Run Container**: Try your container by running `./docker_Krach2025b.sh open`
  See below for instructions how to share files with the host system.
* if sharing files between the docker container and the the host system does not work because of permission issues (`permission denied` or similar), try within the docker container to change the owner rights: 
```bash
cd /dumux/shared
chown -R dumux:dumux .
```
Within your local `dumux-docker` folder on your host system (where you started the docker container) run:
```bash
sudo chown -R $(id -u):$(id -g) .
```

* **Push image to registry**: Push the docker image to DockerHub or the GitLab Docker registry of your dumux module.
  Look at the Registry tab (Deploy-> Container Registry) of your dumux module for help.
  ```bash
  docker login git.iws.uni-stuttgart.de:4567
  docker build -t git.iws.uni-stuttgart.de:4567/dumux-pub/Krach2025b .
  docker push git.iws.uni-stuttgart.de:4567/dumux-pub/Krach2025b
  ```

* Replace the image name in `docker_Krach2025b.sh` with the actual image name
  e.g. git.iws.uni-stuttgart.de:4567/dumux-pub/koch2017a.

* [Optional] Add the Dockerfile to the git repository.

* Add the `docker_Krach2025b.sh` script to the git repository (this is for the user) and add the following lines to your general `README.md`:

Using dumux module Krach2025b with docker
=============================================

**Running docker container with prepared image**

* Open the module image by running:
    ```bash
    ./docker_Krach2025b.sh open
    ```
This creates a and starts a docker container named `dumux_Krach2025b`.
The container will open.

**Sharing files between docker container and host system**

Running a docker container with the script `docker_Krach2025b.sh` will mount the "dumux" directory into the container at `/dumux/shared`. Put files in this folder to share them with the host machine. This could be e.g. VTK files produced by the simulation that you want to visualize on the host machine.