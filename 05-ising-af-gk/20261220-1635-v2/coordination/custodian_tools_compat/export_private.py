"""Private lossless export only after independent terminal reconciliation."""
import os
import sys
import time
import launch
from launch import parse, checked, need, sha, secret, write
from cryptography.fernet import Fernet

def export(config_path,config_digest,digest):
    os.umask(0o077)
    launch.configure(config_path,config_digest)
    ROOT,OUT=launch.ROOT,launch.OUT
    receipt = parse(checked(ROOT/'release.json',digest))
    need(receipt['config_sha256']==config_digest and receipt['terminal_reconciled'] is True and receipt['reviewer']
         and receipt['release_authorized'] is True,'release review')
    end = parse(checked(OUT/'termination.json',receipt['termination_sha256']))
    need(end['completed'] is True and end['job']==receipt['job'],'audit completion')
    token = checked(OUT/'audit/audit.box',end['audit_sha256'])
    raw = Fernet(secret(OUT/'audit.key')).decrypt(token)
    obj = parse(raw)
    need(obj['attestation']['job']==end['job'] and obj['attestation']['registration']==receipt['authorization_sha256'],'audit binding')
    folder = ROOT/'release-private'
    folder.mkdir(mode=0o700)
    write(folder/'audit.json',raw)
    import json
    write(folder/'export.json',json.dumps(dict(time=time.time(),sha256=sha(raw),
          release_record=digest,audit_sha256=end['audit_sha256'])).encode())

if __name__=='__main__':
    export(*sys.argv[1:])
