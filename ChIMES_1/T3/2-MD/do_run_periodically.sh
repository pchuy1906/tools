#!/bin/bash

while true; do
    echo "*************************" >> OUTPUT
    date >> OUTPUT
    ./DO_0_SETUP.sh >> OUTPUT
    sleep 60
done

