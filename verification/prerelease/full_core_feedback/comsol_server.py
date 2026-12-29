"""usage: comsol_server.py XCH_DIR NCHANNELS MPH_FILE [cores]"""
import sys
import exchange_np
from channels_comsol import ComsolChannels
C = ComsolChannels(int(sys.argv[2]), cores=int(sys.argv[4]) if len(sys.argv) > 4 else 8, mph_file=sys.argv[3])
print('COMSOL', C.version, 'ready, elements', C.nel, flush=True)
try: exchange_np.serve(sys.argv[1], C)
finally: C.close()
