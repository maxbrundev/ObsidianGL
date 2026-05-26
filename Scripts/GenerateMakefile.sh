#!/usr/bin/env bash

cd "$(dirname "$0")/.."

cmake -S . -B .build -G "Unix Makefiles"
