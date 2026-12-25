args <- commandArgs(TRUE); outdir <- args[1]
source_lines <- readLines("sim_edger.R"); eval(parse(text=source_lines[2:grep("^mk\\(\"E1_", source_lines)-1]))
mk("E17_batch_20k", 20000, rep(c("A","B"), each=4), batch=rep(c("A","B"), 4), seed=17)
mk("E18_batch_nested", 3000, c("A","A","B","B"), batch=c("A","A","A","B"), seed=18)
mk("E19_sparse", 3000, rep(c("A","B"), each=3), seed=19, depth=0.01, lowfrac=0.7, zerofrac=0.3)
mk("E20_batch_low", 3000, rep(c("A","B"), each=3), batch=c("A","B","C","A","B","C"), seed=20, depth=0.05, lowfrac=0.4, zerofrac=0.2)
mk("E21_3grp_batch", 2000, c("A","B","C","A","B","C"), batch=c("A","A","A","B","B","B"), seed=21)
mk("E22_2x2_norm", 2000, c("A","A","B","B"), seed=22, norm=TRUE)
