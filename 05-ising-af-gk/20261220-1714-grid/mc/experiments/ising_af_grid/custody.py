"""Private custody entry points. Trusted registrations and keys supplied separately."""
from hashlib import sha256
from pathlib import Path
from aggregate import calibrate, validate, release, validation_plan, digest, require
from transport import save, decode


def seal(target, key, obj):
    folder = Path(target)
    require(folder.is_absolute())
    folder.mkdir(mode=0o700)
    save(folder, 'payload', key, obj)
    # Private receipt. Register independently before providing to the next stage.
    return dict(content=digest(obj), ciphertext=sha256((folder/'payload.box').read_bytes()).hexdigest())


def read(source):
    folder, key, receipt = source
    path = Path(folder)/'payload.box'
    require(path.is_absolute() and not path.is_symlink() and path.is_file())
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == receipt['ciphertext'])
    obj = decode(key.decrypt(raw))
    require(digest(obj) == receipt['content'])
    return obj


def extract(target, coverage_target, key, coverage_key, mc_key, attestation):
    from summary import from_lock
    require('ed' not in attestation)
    record, coverage = from_lock(mc_key, attestation)
    detail = seal(coverage_target, coverage_key, coverage)
    return seal(target, key, record), detail


def collect_cells(sources, split, points):
    records, registration = {}, {}
    expected = {f'{n}/{p}' for n in (2,3) for p in points}
    for label, source in sources.items():
        registration[label] = 'unverified'
        if label not in expected:
            continue
        try:
            record = read(source)
            require(record['cell']['split'] == split)
            records[label] = record
            registration[label] = source[2]['content']
        except Exception as exc:
            registration[label] = 'invalid:'+type(exc).__name__
    return records, registration


def lock_calibration(target, key, calibration_sources):
    return seal(target, key, calibrate(*collect_cells(calibration_sources,0,range(9))))


def replication_inputs(cal_source):
    # For private scheduler use only. No validation or ED keys at this stage.
    return validation_plan(read(cal_source), cal_source[2]['content'])


def lock_validation(target, key, cal_source, validation_sources):
    cal = read(cal_source)
    receipt = cal_source[2]['content']
    validation_plan(cal,receipt)
    payloads = collect_cells(validation_sources,1,cal['validation'])
    return seal(target, key, validate(cal,receipt,*payloads))


def finalize(target, key, cal_source, val_source, audit_sources):
    cal, val = read(cal_source), read(val_source)
    require(val['calibration_lock'] == cal_source[2]['content'])
    expected = {f'{s}/{n}/{p}' for s,points in enumerate((range(9),cal['validation']))
                for n in (2,3) for p in points}
    audits, registered = {}, {}
    for label, source in audit_sources.items():
        registered[label] = 'unverified'
        if label not in expected:
            continue
        try:
            audits[label] = read(source)
            registered[label] = source[2]['content']
        except Exception as exc:
            registered[label] = 'invalid:'+type(exc).__name__
    return seal(target, key, release(cal,val,val_source[2]['content'],audits,registered))
