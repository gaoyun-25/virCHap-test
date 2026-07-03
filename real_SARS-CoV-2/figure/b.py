import numpy as np
import matplotlib.pyplot as plt

# 创建示例数据
gradient = np.linspace(0, 1, 256)
gradient = np.vstack((gradient, gradient))

# 选择要展示的颜色映射
cmaps = ['viridis', 'plasma', 'inferno', 'magma', 'cividis', 
              'Greys', 'Blues', 'Greens', 'Oranges', 'Reds', 
              'YlOrRd', 'YlGnBu', 'RdPu', 'BuPu', 'GnBu',
              'RdBu', 'RdYlBu', 'RdYlGn', 'bwr', 'seismic', 'coolwarm',
         'Set1', 'Set2', 'Set3', 'tab10', 'tab20', 'Paired','bone'
         ]

fig, axes = plt.subplots(len(cmaps), 1, figsize=(8, 10))
fig.subplots_adjust(top=0.95, bottom=0.01, left=0.2, right=0.99)

for ax, cmap_name in zip(axes, cmaps):
    ax.imshow(gradient, aspect='auto', cmap=plt.get_cmap(cmap_name))
    ax.text(-0.01, 0.5, cmap_name, va='center', ha='right', fontsize=12,
            transform=ax.transAxes)
    ax.set_axis_off()

plt.suptitle('Matplotlib Color Maps', fontsize=16, y=0.98)
plt.tight_layout()

plt.savefig("Matplotlib Color Maps", bbox_inches='tight')
