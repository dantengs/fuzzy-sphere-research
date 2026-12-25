import subprocess

gdb_cmd = 'gdb -p 417823 --batch -ex "bt 25"'
cmd = [
    r'C:\WINDOWS\System32\OpenSSH\ssh.exe',
    'cluster-example',
    f"ssh example-node-384-3 '{gdb_cmd}'"
]

res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
out = res.stdout.decode('utf-8', errors='replace')
err = res.stderr.decode('utf-8', errors='replace')
print("=== STDOUT ===")
for line in out.splitlines()[-35:]:
    print(line)
print("=== STDERR ===")
for line in err.splitlines()[-20:]:
    print(line)
