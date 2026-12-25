import sys, os
def append(path, text):
    open(path, 'a', encoding='utf-8').write(text)
