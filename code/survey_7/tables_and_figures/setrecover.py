import sys; open('/home/claude/p7/recover.txt','w').write('\n'.join(' '.join(a.split(':')) for a in sys.argv[1:])+'\n'); print(len(sys.argv)-1,'visits')
