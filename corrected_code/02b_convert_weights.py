"""Convert the EfficientNet-PyTorch b2 checkpoint (efficientnet-b2-8bb594d6.pth) to the .npz read by 03_image_features.py.
Usage: python 02b_convert_weights.py efficientnet-b2-8bb594d6.pth b2_torch.npz   (needs PyTorch)"""
import sys,numpy as np,torch
np.savez(sys.argv[2],**{k:v.numpy() for k,v in torch.load(sys.argv[1],map_location='cpu',weights_only=True).items()})
