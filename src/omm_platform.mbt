///|
/// OpenMM Platform 平台枚举对照（第 49 项交付）——
/// Platform.getPlatformByName / getNumPlatforms / getPlatform /
/// supportsKernels / getPropertyNames / getPropertyValue /
/// getDefaultPlugins / speed 的教学级 registry 对照。
///
/// 官方四平台：Reference（CPU 精确参考实现）/ CPU（优化 CPU）/ CUDA
/// （NVIDIA GPU）/ OpenCL（跨平台 GPU）。
///
/// 教学级诚实声明：
///   - registry 为静态声明（离线环境 stub 语义）：平台"可用性"是 registry
///     注册语义而非真实 kernel 加载——isPlatformLoaded 对注册内平台恒 true
///   - speed 分级近似官方相对量级（Reference=1 < CPU=3 < CUDA=OpenCL=50）
///   - 默认属性值对照官方文档（CudaPrecision/OpenCLPrecision 默认 mixed、
///     ReferencePrecision 默认 single、CpuThreads 默认 auto）

// ===========================================================================
// OmmPlatform——平台注册表条目
// ===========================================================================

///|
pub(all) struct OmmPlatform {
  /// 平台名（"Reference"/"CPU"/"CUDA"/"OpenCL"）。
  name : String
  /// 速度分级（官方相对量级教学级近似）。
  speed : Int32
  /// 是否支持自定义 kernel（Reference 不支持）。
  supports_kernels_flag : Bool
  /// 平台属性表（name → 默认值，对照官方文档）。
  properties : Array[(String, String)]
  /// 默认插件表（PairName 对照官方 getDefaultPlugins）。
  plugins : Array[(String, String)]
}

///|
/// 平台名。
pub fn OmmPlatform::platform_name(self : OmmPlatform) -> String {
  self.name
}

///|
/// 速度分级。
pub fn OmmPlatform::speed(self : OmmPlatform) -> Int32 {
  self.speed
}

///|
/// 支持自定义 kernel 判定——官方 supportsKernels 对照。
pub fn OmmPlatform::supports_kernels(self : OmmPlatform) -> Bool {
  self.supports_kernels_flag
}

///|
/// 属性名列表——官方 getPropertyNames 对照（按注册序）。
pub fn OmmPlatform::property_names(self : OmmPlatform) -> Array[String] {
  let out : Array[String] = []
  for kv in self.properties {
    out.push(kv.0)
  }
  out
}

///|
/// 属性值——官方 getPropertyValue 对照（缺失属性 → None 教学级哨兵）。
pub fn OmmPlatform::property_value(
  self : OmmPlatform,
  name : String,
) -> String? {
  for kv in self.properties {
    if kv.0 == name {
      return Some(kv.1)
    }
  }
  None
}

///|
/// 默认插件——官方 getDefaultPlugins 对照（PairName 列表副本）。
pub fn OmmPlatform::default_plugins(
  self : OmmPlatform,
) -> Array[(String, String)] {
  let out : Array[(String, String)] = []
  for kv in self.plugins {
    out.push((kv.0, kv.1))
  }
  out
}

// ===========================================================================
// 预设四平台（对照官方文档默认属性/插件）
// ===========================================================================

///|
/// Reference 平台——CPU 精确参考实现：speed 1、无 kernel、
/// ReferencePrecision 默认 single、默认插件 RPMD。
pub fn omm_platform_reference() -> OmmPlatform {
  OmmPlatform::{
    name: "Reference",
    speed: 1,
    supports_kernels_flag: false,
    properties: [("ReferencePrecision", "single"), ("ReferenceThreads", "auto")],
    plugins: [("RPMD", "RPMDPluginData")],
  }
}

///|
/// CPU 平台——优化 CPU 实现：speed 3、支持 kernel、
/// CpuThreads 默认 auto、默认插件 RPMD + CpuDrude。
pub fn omm_platform_cpu() -> OmmPlatform {
  OmmPlatform::{
    name: "CPU",
    speed: 3,
    supports_kernels_flag: true,
    properties: [("CpuThreads", "auto")],
    plugins: [("RPMD", "RPMDPluginData"), ("CpuDrude", "CpuDrudePluginData")],
  }
}

///|
/// CUDA 平台——NVIDIA GPU：speed 50、支持 kernel、
/// CudaPrecision 默认 mixed、默认插件 RPMD + CudaDrude。
pub fn omm_platform_cuda() -> OmmPlatform {
  OmmPlatform::{
    name: "CUDA",
    speed: 50,
    supports_kernels_flag: true,
    properties: [
      ("CudaPrecision", "mixed"),
      ("CudaDeviceIndex", "0"),
      ("CudaUseBlockingSync", "true"),
      ("CudaDeterministicForces", "false"),
      ("CudaTempDirectory", ""),
    ],
    plugins: [("RPMD", "RPMDPluginData"), ("CudaDrude", "CudaDrudePluginData")],
  }
}

///|
/// OpenCL 平台——跨平台 GPU：speed 50、支持 kernel、
/// OpenCLPrecision 默认 mixed、默认插件 RPMD + OpenCLDrude。
pub fn omm_platform_opencl() -> OmmPlatform {
  OmmPlatform::{
    name: "OpenCL",
    speed: 50,
    supports_kernels_flag: true,
    properties: [
      ("OpenCLPrecision", "mixed"),
      ("OpenCLDeviceIndex", "0"),
      ("OpenCLPlatformIndex", ""),
    ],
    plugins: [
      ("RPMD", "RPMDPluginData"),
      ("OpenCLDrude", "OpenCLDrudePluginData"),
    ],
  }
}

// ===========================================================================
// 注册表（getNumPlatforms/getPlatform/getPlatformByName 对照）
// ===========================================================================

///|
/// 平台注册表——官方 Platform::getNumPlatforms 教学级对照（静态四平台，
/// 注册序 Reference/CPU/CUDA/OpenCL）。
pub fn omm_platform_registry() -> Array[OmmPlatform] {
  [
    omm_platform_reference(),
    omm_platform_cpu(),
    omm_platform_cuda(),
    omm_platform_opencl(),
  ]
}

///|
/// 注册平台数——官方 Platform::getNumPlatforms 对照（= 4）。
pub fn omm_platform_num() -> Int32 {
  4
}

///|
/// 按索引取平台——官方 Platform::getPlatform 对照（越界 → None 教学级哨兵）。
pub fn omm_platform_get(i : Int32) -> OmmPlatform? {
  let reg = omm_platform_registry()
  if i < 0 || i >= reg.length() {
    return None
  }
  Some(reg[i])
}

///|
/// 按名取平台——官方 Platform::getPlatformByName 对照
/// （未知平台 → None；官方为抛异常，教学级哨兵声明）。
pub fn omm_platform_get_by_name(name : String) -> OmmPlatform? {
  for p in omm_platform_registry() {
    if p.name == name {
      return Some(p)
    }
  }
  None
}

///|
/// 平台已加载判定——官方 Platform::isPlatformLoaded 对照
/// （教学级 registry 语义：注册内平台恒 true，未知平台 false）。
pub fn omm_platform_is_loaded(name : String) -> Bool {
  match omm_platform_get_by_name(name) {
    Some(_) => true
    None => false
  }
}
