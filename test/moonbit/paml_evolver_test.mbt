///|
/// PAML evolver tests — MC.mt 控制文件对照 + 序列模拟 stub 诚实声明

///|
test "evolver parse control official" {
  // MC.mt 格式：'name: value' 行，'*' 注释行与空行跳过
  let text = "seed: 12345\n" +
    "seqfile: sim.phy\n" +
    "treefile: sim.nwk\n" +
    "replicates: 4\n" +
    "model: 5\n" +
    "alpha: 0.5\n" +
    "* comment line skipped\n" +
    "\n"
  let ctl = @src.evolver_parse_control(text)
  assert_eq(ctl.sequence_file(), "sim.phy")
  assert_eq(ctl.tree_file(), "sim.nwk")
  assert_eq(ctl.replicates(), 4)
  assert_eq(ctl.seed(), Some(12345))
  assert_eq(ctl.option("alpha"), Some("0.5"))
  assert_eq(ctl.options().length(), 6)
}

///|
test "evolver write control roundtrip" {
  let ctl = @src.evolver_parse_control("seed: 99\nreplicates: 2\n")
  let out = @src.evolver_write_control(ctl)
  let ctl2 = @src.evolver_parse_control(out)
  assert_eq(ctl2.option("seed"), Some("99"))
  assert_eq(ctl2.replicates(), 2)
}

///|
test "evolver control defaults" {
  let ctl = @src.evolver_parse_control("model: 3\n")
  assert_eq(ctl.sequence_file(), "")
  assert_eq(ctl.tree_file(), "")
  assert_eq(ctl.replicates(), 1)
  assert_eq(ctl.seed(), None)
  assert_eq(ctl.option("absent"), None)
}

///|
test "evolver model names" {
  assert_eq(@src.evolver_model_name(0), "JC69")
  assert_eq(@src.evolver_model_name(1), "K2P")
  assert_eq(@src.evolver_model_name(2), "F81")
  assert_eq(@src.evolver_model_name(3), "HKY85")
  assert_eq(@src.evolver_model_name(4), "GTR")
  assert_eq(@src.evolver_model_name(5), "Custom")
  // 未知模型 → EvolverError
  let raised = try {
    ignore(@src.evolver_model_name(9))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised)
}

///|
test "evolver parse control malformed" {
  // 无冒号行 / 空名 / 空值 → EvolverError
  let raised_no_colon = try {
    ignore(@src.evolver_parse_control("no colon here"))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised_no_colon)
  let raised_empty_name = try {
    ignore(@src.evolver_parse_control(": empty-name"))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised_empty_name)
  let raised_empty_value = try {
    ignore(@src.evolver_parse_control("seed: \n"))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised_empty_value)
}

///|
test "evolver simulate stub" {
  // 教学级 stub：status "stub" 诚实声明，参数透传 + 校验
  let ctl = @src.evolver_parse_control("seed: 1\nreplicates: 3\n")
  let sim = @src.evolver_simulate(ctl, sequence_count=4, site_count=500)
  assert_eq(sim.status, "stub")
  assert_eq(sim.replicates, 3)
  assert_eq(sim.sequence_count, 4)
  assert_eq(sim.site_count, 500)
  // 参数校验：单序列 / 零位点报错
  let raised_one_seq = try {
    ignore(@src.evolver_simulate(ctl, sequence_count=1, site_count=500))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised_one_seq)
  let raised_zero_sites = try {
    ignore(@src.evolver_simulate(ctl, sequence_count=4, site_count=0))
    false
  } catch {
    @src.EvolverError(_) => true
  }
  assert_true(raised_zero_sites)
}
