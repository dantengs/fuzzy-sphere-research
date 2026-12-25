import subprocess

gdb_cmd = 'gdb -p 417823 --batch -ex "info symbol 0x00007fd9dad458bb" -ex "info symbol 0x00007fd9dad49d8d"'
cmd = [
    r'C:\WINDOWS\System32\OpenSSH\ssh.exe',
    'cluster-example',
    f"ssh example-node-384-3 '{gdb_cmd}'"
]

res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
out = res.stdout.decode('utf-8', errors='replace')
print(out)
