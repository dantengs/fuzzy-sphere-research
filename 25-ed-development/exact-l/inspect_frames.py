import subprocess

gdb_cmd = 'gdb -p 417823 --batch -ex "thread 1" -ex "bt 30"'
cmd = [
    r'C:\WINDOWS\System32\OpenSSH\ssh.exe',
    'cluster-example',
    f"ssh example-node-384-3 '{gdb_cmd}'"
]

res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
out = res.stdout.decode('utf-8', errors='replace')
for l in out.splitlines()[-35:]:
    print(l)
