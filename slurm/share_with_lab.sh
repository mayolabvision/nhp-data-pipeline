#!/bin/bash
# Let everyone in the lab's group open, change, rename and move a session's files.
# Every stage's SLURM script runs this at the end:   bash slurm/share_with_lab.sh <SESSION>

SESSION="$1"
# Without a session name this would change every session in the lab folder
if [ -z "$SESSION" ]; then
    echo "share_with_lab.sh: no session given, permissions not changed"; exit 1
fi

for DATA_PATH in $(python -c "import config; print(config.PROCESSED_DATA_PATH, config.RAW_DATA_PATH)"); do
    FOLDER="$DATA_PATH/$SESSION"
    [ -d "$FOLDER" ] || continue

    # Same as chmod -R g+rwX, but skips files that are already shared or belong to someone else
    # (only a file's owner can change it). X = folders can be opened, data files don't become programs.
    find "$FOLDER" -ignore_readdir_race -user "$(id -un)" \
        \( -type d ! -perm -070 -o -type f ! -perm -060 \) -exec chmod g+rwX {} +
    echo "Shared with group '$(stat -c %G "$FOLDER")': $FOLDER"
done
