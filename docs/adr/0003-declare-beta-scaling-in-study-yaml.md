# Declare beta scaling in study YAML

The shared study generator evaluates a declarative beta scaling law from the final lattice extent before model-specific resolution, so the same study YAML can reproduce the scaling in either generator. Both manifest formats store one canonical `beta_scaling` string for grouping across studies, while `system.beta` stores the numeric simulation value and the study snapshot preserves the named parameters.
