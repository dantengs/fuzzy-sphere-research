import subprocess

cmd = [
    r'C:\WINDOWS\System32\OpenSSH\ssh.exe',
    'cluster-example',
    'ssh example-node-384-3 "grep 7fd9da /proc/417823/maps"'
]

res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
print(res.stdout.decode('utf-8', errors='replace'))
