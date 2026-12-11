# 50 MHz system clock
create_clock -name clk -period 20.000 [get_ports clk]
derive_clock_uncertainty
# encoder inputs are asynchronous (2-FF synchronized in quad_decoder)
set_false_path -from [get_ports {enc_a enc_b}]
