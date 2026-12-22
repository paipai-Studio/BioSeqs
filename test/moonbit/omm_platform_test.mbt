///|
/// OpenMM Platform 对照测试 — 官方文档默认值手算锚点固化
/// （四平台 Reference/CPU/CUDA/OpenCL；CudaPrecision·OpenCLPrecision 默认
/// mixed、ReferencePrecision 默认 single、CpuThreads 默认 auto；默认插件
/// RPMD 全平台 + CpuDrude/CudaDrude/OpenCLDrude 各自专属；speed 排序
/// Reference(1) < CPU(3) < CUDA(50) = OpenCL(50)；Reference 不支持 kernel）

///|
test "test_omm_platform_registry" {
  // 注册平台数 = 4（官方 Platform::getNumPlatforms 教学级对照）
  assert_eq(@src.omm_platform_num(), 4)
  let reg = @src.omm_platform_registry()
  assert_eq(reg.length(), 4)
  // 注册序 Reference/CPU/CUDA/OpenCL
  assert_eq(reg[0].platform_name(), "Reference")
  assert_eq(reg[1].platform_name(), "CPU")
  assert_eq(reg[2].platform_name(), "CUDA")
  assert_eq(reg[3].platform_name(), "OpenCL")
  // get(i) 全 Some + 越界 None（官方 getPlatform 对照）
  for i = 0; i < 4; i = i + 1 {
    assert_true(@src.omm_platform_get(i) is Some(_))
  }
  assert_true(@src.omm_platform_get(-1) is None)
  assert_true(@src.omm_platform_get(4) is None)
}

///|
test "test_omm_platform_get_by_name" {
  // 官方 getPlatformByName 对照：四名全 Some、未知 None
  for name in ["Reference", "CPU", "CUDA", "OpenCL"] {
    match @src.omm_platform_get_by_name(name) {
      Some(p) => assert_eq(p.platform_name(), name)
      None => abort("platform should exist")
    }
  }
  assert_true(@src.omm_platform_get_by_name("TPU") is None)
  assert_true(@src.omm_platform_get_by_name("") is None)
}

///|
test "test_omm_platform_supports_kernels" {
  // Reference 不支持 kernel（官方 supportsKernels 对照）
  assert_true(!@src.omm_platform_reference().supports_kernels())
  assert_true(@src.omm_platform_cpu().supports_kernels())
  assert_true(@src.omm_platform_cuda().supports_kernels())
  assert_true(@src.omm_platform_opencl().supports_kernels())
}

///|
test "test_omm_platform_speed" {
  // speed 排序不变量：Reference(1) < CPU(3) < CUDA(50) = OpenCL(50)
  assert_eq(@src.omm_platform_reference().speed(), 1)
  assert_eq(@src.omm_platform_cpu().speed(), 3)
  assert_eq(@src.omm_platform_cuda().speed(), 50)
  assert_eq(@src.omm_platform_opencl().speed(), 50)
  assert_true(
    @src.omm_platform_reference().speed() < @src.omm_platform_cpu().speed(),
  )
  assert_true(
    @src.omm_platform_cpu().speed() < @src.omm_platform_cuda().speed(),
  )
}

///|
test "test_omm_platform_properties" {
  // 官方文档默认值锚点
  let cuda = @src.omm_platform_cuda()
  assert_eq(cuda.property_value("CudaPrecision"), Some("mixed"))
  assert_eq(cuda.property_value("CudaDeviceIndex"), Some("0"))
  assert_eq(cuda.property_value("CudaUseBlockingSync"), Some("true"))
  assert_eq(cuda.property_value("CudaDeterministicForces"), Some("false"))
  let cpu = @src.omm_platform_cpu()
  assert_eq(cpu.property_value("CpuThreads"), Some("auto"))
  let opencl = @src.omm_platform_opencl()
  assert_eq(opencl.property_value("OpenCLPrecision"), Some("mixed"))
  let ref_p = @src.omm_platform_reference()
  assert_eq(ref_p.property_value("ReferencePrecision"), Some("single"))
  // 缺失属性 → None（官方 getPropertyValue 语义）
  assert_true(cuda.property_value("CpuThreads") is None)
  assert_true(cuda.property_value("Nonexistent") is None)
  // property_names 长度对照
  assert_eq(cuda.property_names().length(), 5)
  assert_eq(cpu.property_names().length(), 1)
}

///|
test "test_omm_platform_plugins" {
  // 官方 getDefaultPlugins 对照：RPMD 全平台 + Drude 平台专属
  let cuda_plugins = @src.omm_platform_cuda().default_plugins()
  assert_eq(cuda_plugins.length(), 2)
  assert_eq(cuda_plugins[0].0, "RPMD")
  assert_eq(cuda_plugins[1].0, "CudaDrude")
  let cpu_plugins = @src.omm_platform_cpu().default_plugins()
  assert_eq(cpu_plugins.length(), 2)
  assert_eq(cpu_plugins[1].0, "CpuDrude")
  let opencl_plugins = @src.omm_platform_opencl().default_plugins()
  assert_eq(opencl_plugins.length(), 2)
  assert_eq(opencl_plugins[1].0, "OpenCLDrude")
  let ref_plugins = @src.omm_platform_reference().default_plugins()
  assert_eq(ref_plugins.length(), 1)
  assert_eq(ref_plugins[0].0, "RPMD")
}

///|
test "test_omm_platform_is_loaded" {
  // 教学 registry 语义：注册内平台恒 true、未知 false
  for name in ["Reference", "CPU", "CUDA", "OpenCL"] {
    assert_true(@src.omm_platform_is_loaded(name))
  }
  assert_true(!@src.omm_platform_is_loaded("TPU"))
}
