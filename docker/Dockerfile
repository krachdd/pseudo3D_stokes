# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

# Author:
# - David Krach <david.krach@mib.uni-stuttgart.de>

# Krach2025b docker container
# see https://github.com/phusion/baseimage-docker for information on the base image
# It is Ubuntu LTS customized for better Docker compatibility
FROM phusion/baseimage:jammy-1.0.4

LABEL org.opencontainers.image.authors="david.krach@mib.uni-stuttgart.de"

# run Ubuntu update as advised on https://github.com/phusion/baseimage-docker
# Configure apt to run non-interactively
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
    && apt-get upgrade -y -o Dpkg::Options::="--force-confold" \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# install the basic dependencies
RUN apt-get update \
    && apt-get install --no-install-recommends --yes \
    ca-certificates \
    vim \
    python3-dev \
    python3-pip \
    python3-requests \
    python3-venv \
    git \
    pkg-config \
    cmake \
    build-essential \
    gfortran \
    mpi-default-bin \
    mpi-default-dev \
    libsuitesparse-dev \
    libsuperlu-dev \
    libeigen3-dev \
    doxygen \
    wget \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# add the permission helper script to the my_init service
COPY setpermissions.sh /etc/my_init.d/setpermissions.sh

# create a dumux user
# add the welcome message (copied further down) output to bashrc
# make the set permission helper script executable
# add user to video group which enables graphics if desired
RUN useradd -m --home-dir /dumux dumux \
    && echo "cat /dumux/WELCOME" >> /dumux/.bashrc \
    && chmod +x /etc/my_init.d/setpermissions.sh \
    && usermod -a -G video dumux

# switch to the dumux user and set the working directory
USER dumux
WORKDIR /dumux

# create a shared volume communicating with the host
RUN mkdir /dumux/shared
VOLUME /dumux/shared

# This is the message printed on entry
COPY WELCOME /dumux/WELCOME

# Create a Python virtual environment for dumux
RUN python3 -m venv /dumux/venv/dumux

# Activate the virtual environment and install essential Python packages
COPY requirements.txt /dumux/requirements.txt
RUN ["/bin/bash", "-c", "source /dumux/venv/dumux/bin/activate"]
RUN ["/bin/bash", "-c", "/dumux/venv/dumux/bin/pip install -r /dumux/requirements.txt"]

# set git user in case installation requires to apply patches
RUN git config --global user.name "David Krach"
RUN git config --global user.email "david.krach@mib.uni-stuttgart.de"

# Install the dumux module and its dependencies
# This expects the install script to do everything from clone to configure
COPY install_Krach2025b.py /dumux/install_Krach2025b.py
RUN ./install_Krach2025b.py && rm -f /dumux/install_Krach2025b.py

# Add activation of venv and pythonpath to bashrc
RUN ["/bin/bash", "-c", "echo 'source /dumux/venv/dumux/bin/activate' >> /dumux/.bashrc"]
RUN ["/bin/bash", "-c", "echo 'export PYTHONPATH=$PYTHONPATH:$/dumux/dumux/pseudo3d_stokes/preprocessing/localdrag/' >> /dumux/.bashrc"]

# unset git user
RUN git config --global --unset user.name
RUN git config --global --unset user.email

# switch back to root
WORKDIR /dumux
USER root

# set entry point like advised https://github.com/phusion/baseimage-docker
# this sets the permissions right, see above
ENTRYPOINT ["/sbin/my_init", "--quiet", "--", "/sbin/setuser", "dumux", "/bin/bash", "-l", "-c"]

# start interactive shell
CMD ["/bin/bash", "-i"]
