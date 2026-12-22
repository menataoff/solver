from visualiser import Visualiser

vis = Visualiser()

vis.plot_profile(
    "build/my_case/solution.csv",
    labels=["ГКР · HLLC"],
    title="Задача Сода",
    style="both",
    save_path="build/my_case/profile.png",
    show=False
)
