# plt: the ezPlot functions this study uses

The 24 files of this folder are copied byte for byte from ezPlot (https://github.com/RuixLi/ezPlot),
commit `f9dc87840182b5b1a08e4430ec8d5cfff954fa62` (2026-08-12T14:44:45+09:00), with the uncommitted local edits the figures were drawn with:
`bars.m`, `imsc.m`, `lines.m`, `setAx.m` (the edits are in `ezplot_local_edits.diff`).
They are the plotting functions that the figure and pipeline scripts of this study reach
(MATLAB `matlab.codetools.requiredFilesAndProducts`); the rest of ezPlot is not needed.
Packaged on 2026-12-07. ezPlot is a library of one of the authors; these copies are distributed
under the MIT licence of the repository that holds them.

| File | SHA-256 when copied | Local edit |
| --- | --- | --- |
| `+plt/bars.m` | `16d3fefa1388e0f4c76db8ac93ede63d96579ef69b525010cd4daf0b0afdd05d` | yes |
| `+plt/cb.m` | `8c546bdae0f6ec2c1dbbd08ca3e7fec10d8de7b1077340b5f929af9cad3665ad` |  |
| `+plt/fig.m` | `78d17d49183f3b3a6c18482e7b41274baefd13d14eddf3b9c56c8d338d7f58b5` |  |
| `+plt/getcm.m` | `7a1b3953580cecff9950ed9d46e9645c2ebbb8b8f50b51df802817f55322e2e1` |  |
| `+plt/hist.m` | `c4168ced7d0126f60bdbc2e6857c99fc239436824beea67d8304553d8d175307` |  |
| `+plt/im.m` | `3908060e3f6a95845b64179686791aa1c988b19ed2f5b1cd9ca332b2f702fb76` |  |
| `+plt/imsc.m` | `baef0492925e704bb5985ba33bc9f7bb958a949096d868f87c40dfd35a1eba4c` | yes |
| `+plt/lines.m` | `a93e795ce95abdeb0331722818da2ac6107a88f22735d22f1431a5d31c1bfcf2` | yes |
| `+plt/mat.m` | `dca7e0e07ce774c9638271260045ac18e2d83a58347bbe9659855bc7cb2c24e2` |  |
| `+plt/montage.m` | `318019d09a4598816d2c29d54a41c13768098c82f0f329e234d4860bb3872532` |  |
| `+plt/private/applyAxSettings.m` | `864727428d41333a1ce0a2066f975916dbdced282052fc79ff1f3b3541c2f88f` |  |
| `+plt/private/applyOps.m` | `d4808e74deaa9780d2514a71661711b09ada82d34c9559f80961ea788454bfef` |  |
| `+plt/private/fig.m` | `f13318612d5cd8db54fbc364c7a66bffff7bd34d8f0d8773ff8f9d28fdef34c5` |  |
| `+plt/private/getGroupColor.m` | `23616a7ed43b0a1f663eed16cd753bdfdaa3a38de8c56fd37be43e34de7fd452` |  |
| `+plt/private/getclim.m` | `79ee853fb0d4bcd5c9aa71a5d1821f8f007a38bc4fb890877e595a28e26dc49e` |  |
| `+plt/private/getcm.m` | `7353f7661117d3f070e91cc5d4386cbda9bcc563c33a93db3a33b8f78f95b6b4` |  |
| `+plt/private/mustBeColor.m` | `25109dec455dcbffca81d50fed5f5a8bd6c7c278493cb927d5e734e56ce5ba9c` |  |
| `+plt/private/parseOps.m` | `121de18848abecd4a19442b68d39b3dd4c8b2bbe72cb16c82f65c04eaede7fe5` |  |
| `+plt/private/stitch.m` | `5be28d99a89a8d1986fd6a17970a538a11310a3b112e307982feb9d8451bfb58` |  |
| `+plt/save.m` | `a8a362b7f247bab2912b840cdb0e6c88eaad72e1842161162d1904dd6cd61554` |  |
| `+plt/scalebar.m` | `8b282e78a5edeb99317bedbfa9e4ad3314b3b9616b8311b3040fa26c0551d37d` |  |
| `+plt/scatter.m` | `2f27e457e9b7ff2189aaef5784dfef9b36dc677f53c1673fc98cb6677eb50bd1` |  |
| `+plt/setAx.m` | `e346b439e8090fc498b10723ae6d7e8ecb41d630c38895887cdd265dfdd4efc3` | yes |
| `+plt/ts.m` | `99367905837f9efc03cea431f4a941a5b7cdb056b780f453988c28eb9d8ef894` |  |
