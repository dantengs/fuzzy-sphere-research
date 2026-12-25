"""Bind the accepted benchmark to the complete immutable deployment manifest."""
import hashlib,json,sys
from pathlib import Path
root=Path(sys.argv[1])
profile=json.loads((root/'results/release_profile.json').read_text())
assert profile['schema']=='zhou-v005-release-v1' and profile['status']=='accepted'
assert hashlib.sha256((root/'deployment.sha256').read_bytes()).hexdigest()==profile['deployment_manifest_sha256']
print('ACCEPTED_DEPLOYMENT_BUNDLE_UNCHANGED')
