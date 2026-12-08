# GRChombo 本地测试备忘录

在 Windows 上通过 Ubuntu 24.04（WSL 2）编译和运行小规模测试。正式计算时，把修改后的源码带到超算，用集群的编译器和依赖重新构建。

## 本机已就绪的 Chombo

- 源码在 Windows 的 `E:\Chombo`，对应 WSL 的 `/mnt/e/Chombo`。这是 GRChombo 使用的定制版 Chombo 3.2。
- `CHOMBO_HOME` 应指向 **`/mnt/e/Chombo/lib`**。静态库在这个目录下，头文件在 `/mnt/e/Chombo/lib/include`。
- 本地配置保存在 `E:\Chombo\lib\mk\Make.defs.local`。当前构建使用三维、双精度、MPI、OpenMP、并行 HDF5 和 LAPACK/BLAS，设置了 `OPT=TRUE`、`DEBUG=FALSE` 和 `NAMESPACE=TRUE`。
- 已安装 GCC/GFortran 13.3、Open MPI 4.1.6、并行 HDF5 1.10.10 和 C shell。编译与测试使用了 WSL 当前约 31 GiB 的内存配置。

## 在另一个项目中使用

在 Ubuntu WSL 终端里运行以下命令。若换了终端，在新终端重新设置 `CHOMBO_HOME`。

```bash
export CHOMBO_HOME=/mnt/e/Chombo/lib
```

进入新项目所选的测试或算例目录，再编译该目标。如果新项目保留了标准的 `Tests/AMRInterpolatorTest`，可以用它检查 Chombo 的链接和 MPI 运行。将第一行的路径替换为新项目在 WSL 中的实际路径。

```bash
cd /path/to/GRChombo/Tests/AMRInterpolatorTest
make -j6 AMRInterpolatorTest
OMP_NUM_THREADS=2 mpirun -n 2 ./AMRInterpolatorTest3d*.ex AMRInterpolatorTest.inputs
grep -F 'BasicAMRInterpolator test passed.' pout.0
```

当前 Chombo 静态库可以直接复用。如果改了 Chombo 的编译器或构建选项，按新配置重编 Chombo，并让 GRChombo 使用相同的配置。[GRChombo Wiki 的 Chombo 编译说明](https://github.com/GRTLCollaboration/GRChombo/wiki/Compiling-Chombo) · [GRChombo 编译说明](https://github.com/GRTLCollaboration/GRChombo/wiki/Compiling-GRChombo)

## 已验证的测试

- Chombo `broadcastTest` 通过，验证了 MPI 广播。
- Chombo `HDF5boxIO` 通过，验证了并行 HDF5 读写。
- `E:\3D-BS-AIxNR-AIxNR` 中的 `AMRInterpolatorTest` 在 WSL 临时目录构建，链接上述 Chombo 静态库后通过。运行输出确认了 2 个 MPI 进程和每进程 2 个 OpenMP 线程。
