#!/usr/bin/env bash
set -euo pipefail

STATE_JSON="/Volumes/NVME/kawasaki/outputs/aws_cluster_state.json"
eval "$(python3 -c '
import json
d = json.load(open("'"$STATE_JSON"'"))
for k, v in d.items():
    print(f"{k}=\"{v}\"")
')"

OUT_DIR="/Volumes/NVME/kawasaki/data/processed/m5_pilot/aws_downloads"
mkdir -p "$OUT_DIR"

W1_TAR="aws_results_gse_pilot.tar.gz"
W1_DONE=0
W2_TAR="aws_results_compact.tar.gz"
W2_DONE=0

SSH_OPTS=(-o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o ConnectTimeout=15 -i "$KEY_FILE")

check_and_harvest() {
  local label="$1" iid="$2" ip="$3" tarname="$4"
  local st
  st=$(ssh "${SSH_OPTS[@]}" "ubuntu@$ip" "cat /work/aws_status.json 2>/dev/null || echo '{}'" 2>/dev/null || echo '{}')
  local status stage
  status=$(python3 -c 'import json,sys; d=json.loads(sys.stdin.read() or "{}"); print(d.get("status","setup"))' <<< "$st" 2>/dev/null || echo "unreachable")
  stage=$(python3 -c 'import json,sys; d=json.loads(sys.stdin.read() or "{}"); s=d.get("stages",{}); c=d.get("current_stage",""); print(f"{c} {s}")' <<< "$st" 2>/dev/null || echo "")
  echo "[$(date -u +%FT%TZ)] $label ($iid @ $ip): status=$status $stage"

  if [ "$status" = "completed" ]; then
    echo "[$(date -u +%FT%TZ)] $label COMPLETED! Downloading /work/$tarname ..."
    if ! scp "${SSH_OPTS[@]}" "ubuntu@$ip:/work/$tarname" "$OUT_DIR/${label}_${tarname}"; then
      echo "[$(date -u +%FT%TZ)] WARNING: scp failed for $label, will retry next poll."
      return 1
    fi
    scp "${SSH_OPTS[@]}" "ubuntu@$ip:/work/logs_worker.log" "$OUT_DIR/${label}_worker.log" 2>/dev/null || true
    if tar -tzf "$OUT_DIR/${label}_${tarname}" >/dev/null 2>&1; then
      echo "[$(date -u +%FT%TZ)] Verified $OUT_DIR/${label}_${tarname} ($(stat -f%z "$OUT_DIR/${label}_${tarname}") bytes). Terminating $iid ..."
      aws ec2 terminate-instances --region "$REGION" --instance-ids "$iid" --output text 2>/dev/null || true
      ssh "${SSH_OPTS[@]}" "ubuntu@$ip" "sudo shutdown -h now" 2>/dev/null || true
      echo "[$(date -u +%FT%TZ)] Sent terminate + shutdown-to-terminate to $label ($iid @ $ip)."
      return 0
    else
      echo "[$(date -u +%FT%TZ)] WARNING: tarball verification failed for $label, will retry next poll."
      return 1
    fi
  fi

  local ec2_state
  ec2_state=$(aws ec2 describe-instances --region "$REGION" --instance-ids "$iid" --query "Reservations[0].Instances[0].State.Name" --output text 2>/dev/null || echo "unknown")
  if [ "$ec2_state" = "terminated" ] || [ "$ec2_state" = "shutting-down" ]; then
    echo "[$(date -u +%FT%TZ)] $label ($iid) is already $ec2_state."
    return 0
  fi
  return 1
}

while [ "$W1_DONE" -eq 0 ] || [ "$W2_DONE" -eq 0 ]; do
  if [ "$W1_DONE" -eq 0 ]; then
    if check_and_harvest "worker1_gse" "$W1_ID" "$W1_IP" "$W1_TAR"; then
      W1_DONE=1
    fi
  fi
  if [ "$W2_DONE" -eq 0 ]; then
    if check_and_harvest "worker2_coronary" "$W2_ID" "$W2_IP" "$W2_TAR"; then
      W2_DONE=1
    fi
  fi
  if [ "$W1_DONE" -eq 0 ] || [ "$W2_DONE" -eq 0 ]; then
    sleep 180
  fi
done

echo "[$(date -u +%FT%TZ)] Both workers harvested & terminated! Cleaning up SG & KeyPair..."
aws ec2 wait instance-terminated --region "$REGION" --instance-ids "$W1_ID" "$W2_ID" 2>/dev/null || true
aws ec2 delete-security-group --region "$REGION" --group-id "$SG_ID" 2>/dev/null || true
aws ec2 delete-key-pair --region "$REGION" --key-name "$KEY_NAME" 2>/dev/null || true
echo "[$(date -u +%FT%TZ)] ALL AWS RESOURCES TERMINATED AND CLEANED UP!"
