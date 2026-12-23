#!/bin/bash
# Backup script for NimbleCAS to NAS
# Olumuyiwa Oluwasanmi
#
# The NAS is a PRIVATE, full working-state backup, so config/.env IS included here
# (it holds credentials). config/.env must still NEVER be committed/pushed to the git
# remotes (github/gitea/mgpu) — it is .gitignored for exactly that reason. Only the
# git path excludes it; the NAS mirror keeps it.

SOURCE_DIR="/mnt/c/ClaudeCodeExec/NimbleCAS"
BACKUP_DIR="/mnt/z/PycharmProjects/NimbleCAS"

echo "Starting backup to NAS..."
echo "Source: $SOURCE_DIR"
echo "Destination: $BACKUP_DIR"

# Create backup directory if it doesn't exist
mkdir -p "$BACKUP_DIR"

# Sync one folder with rsync (excludes build artifacts, cache, logs, symlinks). The NAS mount refuses
# to set file times, so every file is copied each time. Usage: sync_folder <path below the source> [rsync options...]
sync_folder() {
    local folder=$1
    shift
    mkdir -p "$BACKUP_DIR/$folder"
    rsync -r --delete --no-g --no-o --no-p --no-t --no-links --ignore-errors --inplace "$@" \
        --exclude='build/' \
        --exclude='build-win/' \
        --exclude='.git/' \
        --exclude='*.log' \
        --exclude='*.pcm' \
        --exclude='*.obj' \
        --exclude='*.o' \
        --exclude='*.exe' \
        --exclude='*.dll' \
        --exclude='*.so' \
        --exclude='.venv/' \
        --exclude='.av_cache/' \
        --exclude='.claude/' \
        --exclude='.gemini/' \
        "$SOURCE_DIR/$folder" "$BACKUP_DIR/$folder"
}

# The copy waits for the network, so the large folders run side by side. The last job takes everything
# else; a folder it excludes is not deleted from the backup.
jobs=()
for folder in src/ tests/ docs/ external/; do
    [ -d "$SOURCE_DIR/$folder" ] || continue
    sync_folder "$folder" &
    jobs+=($!)
done
sync_folder "" --exclude='/src/' --exclude='/tests/' --exclude='/docs/' --exclude='/external/' &
jobs+=($!)

status=0
for job in "${jobs[@]}"; do
    wait "$job" || status=$?
done

if [ $status -eq 0 ]; then
    echo "✓ Backup completed successfully"
    echo "Backup location: $BACKUP_DIR"
else
    echo "✗ Backup failed with error code $status"
    exit 1
fi
