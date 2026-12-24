#!/bin/bash
# build circle-in-circle-24.zip from the repository folder
cd /mnt/project-files
rm -f circle-in-circle-24.zip
zip -qr circle-in-circle-24.zip circle-in-circle-24 -x 'circle-in-circle-24/work/__pycache__/*'
ls -la circle-in-circle-24.zip
