# Mô hình hóa bài toán, hình học và visibility

TV1: Nguyễn Hoàng Việt (`NHViet03`). Mã nguồn: `interfaces.py`, `geometry/` (`mesh.py`, `camera.py`, `bvh.py`, `candidates.py`, `visibility.py`, `cache.py`, `study.py`), `tests/fixtures/visibility_6x4.py`, `tests/test_geometry.py`, `configs/geometry_study.json`, `data/meshes/`.

Trạng thái: hoàn thành bản nháp kèm số liệu thực nghiệm của tầng hình học (`geometry/`). Các bảng thời gian, bộ đếm độc lập ngôn ngữ, ablation 30 seed và giản lược mesh dưới đây được sinh trực tiếp từ `python -m geometry.study all --config configs/geometry_study.json --out results/tv1`. Phần kết luận toàn cục của cả báo cáo sẽ được ghép ở tuần 6 sau khi tích hợp đủ kết quả từ `setcover/` (TV2), `tsp/` + `bircher/` (TV3), `routing/` + `experiments/` (TV4) và `extensions/` (TV5).

## 1. Giới thiệu và các hướng tiếp cận

Kiểm tra tự động các công trình hạ tầng lớn (cầu đường, tháp đồng hồ, nhà máy điện mặt trời, tổ hợp cao tầng) bằng máy bay không người lái (UAV) mang camera đòi hỏi một chu trình bay không va chạm sao cho toàn bộ bề mặt công trình đều được ghi hình đạt chuẩn quang học với quãng đường bay ngắn nhất. Khác với bài toán phủ mặt phẳng 2D (lawn-mowing / boustrophedon), trong không gian 3D công trình có hình học lồi lõm tùy ý, tự che khuất (self-occlusion), và tư thế camera thuộc không gian cấu hình 5 bậc tự do:

```math
(x, y, z, \psi, \phi) \in \mathbb{R}^3 \times [-\pi, \pi] \times \left[-\frac{\pi}{2}, \frac{\pi}{2}\right].
```

Trong tài liệu quy hoạch đường bay kiểm tra 3D, ba nhánh tiếp cận tiêu biểu giải quyết bài toán này theo các đánh đổi rất khác nhau (đặt $`n = \lvert F \rvert`$ là số mặt tam giác của bề mặt và $`m = \lvert V \rvert`$ là số viewpoint ứng viên):

| Hướng tiếp cận | Công trình đại diện | Ý tưởng cốt lõi | Ưu điểm | Hạn chế |
| :---- | :---- | :---- | :---- | :---- |
| **Lấy mẫu lại viewpoint lặp hai bước** | Bircher et al., *ICRA* 2015 / *Autonomous Robots* 2016 (`StructuralInspectionPlanner`) | Gán mỗi tam giác một viewpoint khả thi ban đầu, tối ưu tour bằng LKH, sau đó lặp việc lấy mẫu lại viewpoint trong miền nhìn thấy của từng tam giác để giảm chi phí nối cạnh trước/sau rồi gọi lại LKH | Xét trực tiếp chi phí đường bay khi tinh chỉnh vị trí chụp; tương thích tự nhiên với ràng buộc cảm biến trên triangle mesh | Giữ một viewpoint cho mỗi mặt nên số điểm dừng lớn khi $`n`$ lớn; mỗi vòng lặp tốn nhiều truy vấn ray casting và giải lại TSP |
| **Phân rã phân cấp dựa trên skeleton** | Feng et al., *ICRA* 2024 (`FC-Planner`, arXiv:2309.13882) | Trích xuất đường xương (ROSA skeleton) của công trình, chia không gian thành các vùng con đơn giản dọc nhánh xương, sinh ít viewpoint chất lượng cao theo từng vùng rồi nối tuyến toàn cục | Chia để trị giảm mạnh kích thước từng bài toán con; tốc độ lập kế hoạch nhanh hơn trên 10 lần và đạt coverage xấp xỉ 97,5% trên cảnh *Pipe* | Thuật toán trích skeleton 3D phức tạp, nhạy tham số trên bề mặt mỏng hoặc hở; khó chứng minh cận xấp xỉ lý thuyết |
| **Tách hai pha: Set Cover + Metric TSP** | Chvátal (1979) + Lin–Kernighan–Helsgaun / Christofides (pipeline chính của nhóm) | Rời rạc hóa không gian thành tập ứng viên hữu hạn $`V`$, dựng ma trận nhị phân $`\mathrm{Vis} \in \{0, 1\}^{n \times m}`$, giải Set Cover chọn tập nhỏ nhất $`S \subseteq V`$ đạt ngưỡng phủ $`\tau`$, rồi giải TSP không va chạm trên $`S`$ | Tách biệt sạch sẽ hình học 3D với tối ưu tổ hợp; cho phép chứng minh chặt chẽ cận $`H(\Delta) \le \ln n + 1`$ (pha 1), cận $`2`$ và $`3/2`$ (pha 2), đồng thời đo optimality gap qua ILP và Held–Karp | Pha 1 tối thiểu $`\lvert S \rvert`$ mà bỏ qua khoảng cách giữa các viewpoint nên chịu sai số tách pha so với TSP with Neighborhoods (TSPN) |

**Lý do nhóm chọn kiến trúc hai pha Set Cover + TSP làm trục chính** (kèm tái hiện vòng lặp Bircher ở TV3 và phương pháp gộp ở TV5): (i) ma trận $`\mathrm{Vis}`$ và ma trận khoảng cách $`D`$ đóng vai trò giao diện toán học tường minh giúp 5 thành viên phát triển, kiểm thử và đo gap độc lập trên từng bài toán NP-khó kinh điển; (ii) cung cấp mốc chuẩn (baseline) có cận xấp xỉ chứng minh được trước khi đối chiếu thực nghiệm với Bircher (2016) và metaheuristic chọn đồng thời viewpoint cùng tour.

## 2. Mô hình hình thức và ký hiệu chung

Ký hiệu dưới đây được thống nhất xuyên suốt các phần của cả nhóm:

* **Bề mặt công trình (Triangle Mesh):** $`\mathcal{M} = (P_{\mathcal{M}}, F)`$ gồm tập đỉnh $`P_{\mathcal{M}} \subset \mathbb{R}^3`$ và tập $`n = \lvert F \rvert`$ mặt tam giác $`F = \{f_1, \dots, f_n\}`$. Mỗi tam giác $`f = (\mathbf{v}_{f,0}, \mathbf{v}_{f,1}, \mathbf{v}_{f,2})`$ có trọng tâm $`\mathbf{c}_f = \frac{1}{3}(\mathbf{v}_{f,0} + \mathbf{v}_{f,1} + \mathbf{v}_{f,2}) \in \mathbb{R}^3`$, diện tích $`a_f = \frac{1}{2}\lVert (\mathbf{v}_{f,1} - \mathbf{v}_{f,0}) \times (\mathbf{v}_{f,2} - \mathbf{v}_{f,0}) \rVert_2 \gt 0`$, và pháp tuyến đơn vị hướng ra ngoài $`\mathbf{n}_f \in \mathbb{R}^3`$ ($`\lVert \mathbf{n}_f \rVert_2 = 1`$). Tổng diện tích bề mặt là $`A = \sum_{f \in F} a_f`$.
* **Không gian tự do và bán kính an toàn UAV:** gọi $`\Omega_{\mathrm{solid}} \subset \mathbb{R}^3`$ là phần đặc của công trình và $`r_{\mathrm{uav}} \ge 0`$ là khoảng cách an toàn tối thiểu tới bề mặt. Tập vị trí hợp lệ của tâm UAV là:

```math
\mathcal{X}_{\mathrm{free}} = \left\{ \mathbf{p} \in \mathbb{R}^3 \setminus \Omega_{\mathrm{solid}} : \min_{\mathbf{x} \in \mathcal{M}} \lVert \mathbf{p} - \mathbf{x} \rVert_2 \ge r_{\mathrm{uav}} \right\}.
```

* **Mô hình camera $`\mathcal{C} = (\alpha_h, \alpha_v, d_{\min}, d_{\max}, \theta_{\max})`$:** góc mở trường nhìn ngang và dọc $`\alpha_h, \alpha_v \in (0, \pi)`$ (hoặc nón đối xứng góc mở $`\alpha \in (0, \pi)`$), khoảng cách làm việc $`[d_{\min}, d_{\max}]`$ với $`0 \lt d_{\min} \lt d_{\max}`$, và góc tới bề mặt tối đa $`\theta_{\max} \in (0, \pi/2]`$.
* **Tập viewpoint ứng viên:** $`V = \{v_1, \dots, v_m\}`$ với $`m = \lvert V \rvert`$; mỗi ứng viên $`v = (\mathbf{p}_v, \psi_v, \phi_v)`$ gồm vị trí $`\mathbf{p}_v \in \mathcal{X}_{\mathrm{free}}`$, góc phương vị (yaw) $`\psi_v \in [-\pi, \pi]`$ và góc ngẩng (pitch) $`\phi_v \in [-\pi/2, \pi/2]`$ tính bằng radian.
* **Quan hệ nhìn thấy và ma trận visibility:** $`\mathrm{Vis} \in \{0, 1\}^{n \times m}`$, trong đó $`\mathrm{Vis}[f, v] = 1`$ khi và chỉ khi cặp $`(f, v)`$ thỏa đồng thời bốn điều kiện hình học ở Mục 3. Ký hiệu $`\mathrm{Vis}(v) = \{f \in F : \mathrm{Vis}[f, v] = 1\}`$ là tập tam giác nhìn thấy từ $`v`$, $`F_{\mathrm{cov}} = \bigcup_{v \in V} \mathrm{Vis}(v)`$ là tập tam giác phủ được bởi tập ứng viên $`V`$, và $`A_{\mathrm{cov}} = \sum_{f \in F_{\mathrm{cov}}} a_f`$ là diện tích phủ được tối đa.
* **Hàm diện tích phủ của tập con $`S \subseteq V`$:** đặt $`\mathrm{Cov}(S) = \bigcup_{v \in S} \mathrm{Vis}(v)`$ và $`c(S) = \sum_{f \in \mathrm{Cov}(S)} a_f`$. Tỷ lệ phủ trên toàn bộ công trình là $`c(S) / A`$, còn tỷ lệ phủ trên phần phủ được là $`c(S) / A_{\mathrm{cov}}`$.
* **Khoảng cách không va chạm:** với hai viewpoint $`u, v \in V`$, $`d_{\mathrm{free}}(u, v)`$ là độ dài đường đi ngắn nhất không cắt vật cản giãn nở trong $`\mathcal{X}_{\mathrm{free}}`$ (xấp xỉ trên lưới voxel 26-láng giềng kèm bao đóng metric Floyd–Warshall ở module `routing/`, đảm bảo tính đối xứng và bất đẳng thức tam giác).

**Định nghĩa bài toán hai pha:**

1. **Pha 1 — Weighted Partial Set Cover (`setcover/`, TV2):** Cho $`(\mathrm{Vis}, \{a_f\}_{f \in F}, \tau)`$ với ngưỡng phủ $`\tau \in (0, 1]`$. Tìm tập con $`S \subseteq V`$ cực tiểu hóa số điểm chụp:

```math
\min_{S \subseteq V} \lvert S \rvert \quad \text{sao cho} \quad c(S) = \sum_{f \in \mathrm{Cov}(S)} a_f \ge \tau \cdot A_{\mathrm{cov}}.
```

2. **Pha 2 — Metric Traveling Salesman Problem (`tsp/`, TV3):** Với tập $`k = \lvert S \rvert`$ viewpoint đã chọn $`S = \{v_{s_0}, \dots, v_{s_{k-1}}\}`$ và ma trận khoảng cách $`D \in \mathbb{R}_{\ge 0}^{k \times k}`$ có $`D_{ij} = d_{\mathrm{free}}(v_{s_i}, v_{s_j})`$, tìm hoán vị chu trình $`\pi = (\pi_0, \dots, \pi_{k-1})`$ của $`\{0, \dots, k-1\}`$ cực tiểu hóa độ dài vòng bay khép kín:

```math
\min_{\pi} L(\pi) = \sum_{i=0}^{k-1} D_{\pi_i,\, \pi_{(i+1) \bmod k}}.
```

Giao diện hàm tầng hình học đã chốt cố định trong `PLAN.md` mục 3:
* `load_mesh(path, target_faces) -> Mesh` (`.vertices`, `.faces`, `.normals`, `.areas`)
* `generate_candidates(mesh, n, seed, mode) -> np.ndarray` kích thước `(n, 5)`
* `visibility_matrix(mesh, cands, cam) -> scipy.sparse.csr_matrix` kích thước `(|F|, |V|)`

## 3. Mô hình camera và bốn kiểm tra visibility

Từ góc $`(\psi_v, \phi_v)`$ của viewpoint $`v`$, trục quang học đơn vị $`\mathbf{d}_v`$, trục ngang $`\mathbf{r}_v`$ và trục đứng $`\mathbf{u}_v`$ của hệ tọa độ gắn với camera (góc lăn roll bằng $`0`$, hệ tọa độ thế giới có $`\mathbf{e}_z = (0, 0, 1)^\top`$ hướng lên) được xác định bởi:

```math
\mathbf{d}_v = \begin{bmatrix} \cos\phi_v \cos\psi_v \\ \cos\phi_v \sin\psi_v \\ \sin\phi_v \end{bmatrix}, \quad \mathbf{r}_v = \frac{\mathbf{d}_v \times \mathbf{e}_z}{\lVert \mathbf{d}_v \times \mathbf{e}_z \rVert_2}, \quad \mathbf{u}_v = \mathbf{r}_v \times \mathbf{d}_v.
```

(Khi camera nhìn thẳng đứng dọc trục $`\pm Z`$ làm $`\lVert \mathbf{d}_v \times \mathbf{e}_z \rVert_2 = \lvert \cos\phi_v \rvert \lt 10^{-8}`$, mã thay $`\mathbf{e}_z`$ bằng $`\mathbf{e}_y = (0, 1, 0)^\top`$ để cơ sở $`(\mathbf{d}_v, \mathbf{r}_v, \mathbf{u}_v)`$ luôn trực chuẩn thuận chiều.) Phép biến đổi ngược từ một vector hướng nhìn $`\boldsymbol{\ell} = (\ell_x, \ell_y, \ell_z)^\top \neq \mathbf{0}`$ sang góc tư thế với $`\hat{\boldsymbol{\ell}} = \boldsymbol{\ell} / \lVert \boldsymbol{\ell} \rVert_2`$ là:

```math
\psi = \mathrm{atan2}(\hat{\ell}_y, \hat{\ell}_x), \quad \phi = \arcsin(\hat{\ell}_z).
```

Xét vector nối từ tâm camera $`\mathbf{p}_v`$ tới trọng tâm tam giác $`\mathbf{c}_f`$:

```math
\mathbf{w} = \mathbf{c}_f - \mathbf{p}_v, \quad d = \lVert \mathbf{w} \rVert_2, \quad \hat{\mathbf{w}} = \frac{\mathbf{w}}{d}.
```

Tam giác $`f`$ được nhìn thấy từ viewpoint $`v`$ ($`\mathrm{Vis}[f, v] = 1`$) khi và chỉ khi thỏa đủ bốn kiểm tra sau:

1. **Kiểm tra tầm xa (Range check):** khoảng cách nằm trong dải làm việc an toàn và đủ độ phân giải ảnh:

```math
d_{\min} \le d \le d_{\max}.
```

2. **Kiểm tra hình chóp trường nhìn (Frustum check):** chiếu $`\mathbf{w}`$ lên hệ cơ sở camera đặt $`z_{\mathrm{cam}} = \mathbf{w} \cdot \mathbf{d}_v`$, $`x_{\mathrm{cam}} = \lvert \mathbf{w} \cdot \mathbf{r}_v \rvert`$, $`y_{\mathrm{cam}} = \lvert \mathbf{w} \cdot \mathbf{u}_v \rvert`$. Trọng tâm $`\mathbf{c}_f`$ nằm trong hình chóp chữ nhật $`\alpha_h \times \alpha_v`$ khi:

```math
z_{\mathrm{cam}} > 0, \quad x_{\mathrm{cam}} \le z_{\mathrm{cam}} \tan\left(\frac{\alpha_h}{2}\right), \quad y_{\mathrm{cam}} \le z_{\mathrm{cam}} \tan\left(\frac{\alpha_v}{2}\right).
```

(Trường hợp cấu hình truyền trường nhìn hình nón đối xứng góc $`\alpha`$, điều kiện rút gọn thành $`\hat{\mathbf{w}} \cdot \mathbf{d}_v \ge \cos(\alpha / 2)`$.)

3. **Kiểm tra góc tới bề mặt (Incidence check):** góc giữa tia nhìn ngược từ mặt về camera ($`-\hat{\mathbf{w}}`$) và pháp tuyến ngoài $`\mathbf{n}_f`$ không vượt quá $`\theta_{\max}`$ (với $`\theta_{\max} \le \pi/2`$, các mặt quay lưng có $`-\hat{\mathbf{w}} \cdot \mathbf{n}_f \le 0`$ tự động bị loại):

```math
-\hat{\mathbf{w}} \cdot \mathbf{n}_f \ge \cos\theta_{\max}.
```

4. **Kiểm tra không bị che khuất (Occlusion / Line-of-sight check):** đoạn thẳng mở $`\mathbf{r}(t) = \mathbf{p}_v + t\hat{\mathbf{w}}`$ với $`t \in (\varepsilon_{\mathrm{ray}},\, d - \varepsilon_{\mathrm{target}})`$ không cắt bất kỳ tam giác nào khác $`f' \in F \setminus \{f\}`$. Giao điểm tia – tam giác $`f' = (\mathbf{v}_0, \mathbf{v}_1, \mathbf{v}_2)`$ được giải bằng thuật toán **Möller–Trumbore (1997)**: đặt $`\mathbf{e}_1 = \mathbf{v}_1 - \mathbf{v}_0`$, $`\mathbf{e}_2 = \mathbf{v}_2 - \mathbf{v}_0`$, $`\mathbf{s} = \mathbf{p}_v - \mathbf{v}_0`$, $`\mathbf{p} = \hat{\mathbf{w}} \times \mathbf{e}_2`$ và $`\mathbf{q} = \mathbf{s} \times \mathbf{e}_1`$, nghiệm $`(t, u, v)`$ của $`\mathbf{p}_v + t\hat{\mathbf{w}} = (1 - u - v)\mathbf{v}_0 + u\mathbf{v}_1 + v\mathbf{v}_2`$ là:

```math
\begin{bmatrix} t \\ u \\ v \end{bmatrix} = \frac{1}{\mathbf{e}_1 \cdot \mathbf{p}} \begin{bmatrix} \mathbf{e}_2 \cdot \mathbf{q} \\ \mathbf{s} \cdot \mathbf{p} \\ \hat{\mathbf{w}} \cdot \mathbf{q} \end{bmatrix}.
```

Tam giác $`f' \neq f`$ che khuất tia khi và chỉ khi $`\lvert \mathbf{e}_1 \cdot \mathbf{p} \rvert \gt \varepsilon_{\det}`$, $`u \ge -\varepsilon_b`$, $`v \ge -\varepsilon_b`$, $`u + v \le 1 + \varepsilon_b`$, và $`\varepsilon_{\mathrm{ray}} \lt t \lt d - \varepsilon_{\mathrm{target}}`$ (trong mã: $`\varepsilon_{\det} = 10^{-11}`$, $`\varepsilon_b = 10^{-7}`$, $`\varepsilon_{\mathrm{ray}} = 10^{-6}\max(1, d)`$, $`\varepsilon_{\mathrm{target}} = 10^{-5}\max(1, d)`$).

**Thứ tự lọc thực tế trong `geometry/visibility.py`:** ba kiểm tra đầu chỉ tốn vài phép nhân-cộng vector hóa $`O(1)`$ mỗi cặp nên được thực hiện trước (Range $`\to`$ Frustum $`\to`$ Incidence) để loại hơn 99% số cặp; chỉ những cặp vượt qua cả ba mới sinh tia truy vấn BVH ở Kiểm tra 4.

```text
VISIBILITY-MATRIX(M = (P_M, F), V, cam):
  bvh <- BUILD-SAH-BVH(M, leaf_size = 8)
  rows <- [], cols <- []
  for each batch B of viewpoints in V:
    W[f, v] <- c_f - p_v;  dist_sq[f, v] <- ||W[f, v]||_2^2
    P1 <- {(f, v) : d_min^2 <= dist_sq[f, v] <= d_max^2}                 // Kiem tra 1: tam xa
    P2 <- {(f, v) in P1 : z_cam > 0 and |x_cam| <= z_cam*tan(alpha_h/2)
                                    and |y_cam| <= z_cam*tan(alpha_v/2)} // Kiem tra 2: frustum
    P3 <- {(f, v) in P2 : -(W[f,v]/dist) . n_f >= cos(theta_max)}        // Kiem tra 3: goc toi
    blocked <- BVH-ANY-HIT-BEFORE(bvh, origins=p_v, dirs=W/dist, d=dist, ignore=f, pairs=P3)
    append {(f, v) in P3 : not blocked} to (rows, cols)
  return CSR-MATRIX(rows, cols, shape = (|F|, |V|))
```

**Bất biến và tính đúng:** mỗi bước lọc chỉ loại các cặp vi phạm điều kiện cần tương ứng; ở Kiểm tra 4, dung sai tọa độ tỷ cự $`\varepsilon_b = 10^{-7}`$ giữ cho tia đi đúng qua cạnh chung giữa hai tam giác tường không bị lọt khe số học dấu phẩy động, trong khi cận trên $`t \lt d - \varepsilon_{\mathrm{target}}`$ và điều kiện $`f' \neq f`$ đảm bảo mặt đích $`f`$ và các mặt kề chung cạnh không tự che trọng tâm $`\mathbf{c}_f`$. Unit test `test_bvh_matches_bruteforce_on_real_stl_mesh` và `test_occlusion_blocks_face_behind_wall` kiểm chứng ma trận từ SAH-BVH trùng khít tuyệt đối với vét cạn Möller–Trumbore (`(vis_bvh != vis_bf).nnz == 0`).

## 4. Sinh viewpoint ứng viên và giản lược mesh

### 4.1 Ba chiến lược sinh ứng viên (`geometry/candidates.py`)

Hàm `generate_candidates(mesh, n, seed, mode)` sinh mảng kích thước `(n, 5)` gồm `[x, y, z, yaw, pitch]` với bộ sinh số ngẫu nhiên độc lập `np.random.default_rng(seed)`:

* **`normal` (Normal-offset sampling):** chọn tam giác $`f = (\mathbf{v}_0, \mathbf{v}_1, \mathbf{v}_2) \in F`$ với xác suất tỷ lệ thuận diện tích $`p_f = a_f / A`$. Lấy mẫu điểm đều $`\mathbf{q} \in f`$ bằng cách rút $`r_1, r_2 \sim \mathcal{U}(0, 1)`$, đặt $`(r_1, r_2) \leftarrow (1 - r_1, 1 - r_2)`$ nếu $`r_1 + r_2 \gt 1`$, rồi tính:

```math
\mathbf{q} = \mathbf{v}_0 + r_1(\mathbf{v}_1 - \mathbf{v}_0) + r_2(\mathbf{v}_2 - \mathbf{v}_0).
```

Hướng đẩy ra ngoài được nhiễu hóa nhẹ $`\tilde{\mathbf{n}} = (\mathbf{n}_f + \boldsymbol{\delta}) / \lVert \mathbf{n}_f + \boldsymbol{\delta} \rVert_2`$ với $`\boldsymbol{\delta} \sim \mathcal{N}(\mathbf{0}, \sigma^2 \mathbf{I}_3)`$ ($`\sigma = 0.25`$, giữ $`\tilde{\mathbf{n}} \cdot \mathbf{n}_f \ge 0.35`$ để điểm luôn nằm phía ngoài mặt phẳng chứa $`f`$). Chọn khoảng cách $`d \sim \mathcal{U}[d_{\mathrm{low}}, d_{\mathrm{high}}]`$, đặt $`\mathbf{p}_v = \mathbf{q} + d\tilde{\mathbf{n}}`$ và hướng trục quang học nhìn về $`\mathbf{q}`$ theo $`\boldsymbol{\ell} = \mathbf{q} - \mathbf{p}_v`$. Chiến lược này tập trung mật độ mẫu vào các hốc lõm, sân trong và gầm cầu.

* **`uniform` (Uniform shell sampling):** lấy mẫu đều vị trí $`\mathbf{p}_v`$ trong hộp bao mở rộng $`[\mathbf{b}_{\min} - d_{\mathrm{high}},\, \mathbf{b}_{\max} + d_{\mathrm{high}}]`$, giữ lại các điểm có khoảng cách tới bề mặt nằm trong lớp vỏ $`[\max(r_{\mathrm{clear}}, 0.5 d_{\mathrm{low}}),\, d_{\mathrm{high}}]`$ (truy vấn qua `cKDTree` dựng trên đỉnh, trung điểm cạnh và trọng tâm mặt), rồi hướng camera về trọng tâm mặt gần nhất $`\mathbf{c}_{f^*}`$ kèm nhiễu góc nhỏ:

```math
\boldsymbol{\ell} = \frac{\mathbf{c}_{f^*} - \mathbf{p}_v}{\lVert \mathbf{c}_{f^*} - \mathbf{p}_v \rVert_2} + \boldsymbol{\eta}, \quad \boldsymbol{\eta} \sim \mathcal{N}(\mathbf{0}, 0.12^2 \mathbf{I}_3).
```

* **`hybrid` (50% `normal` + 50% `uniform`):** kết hợp $`\lceil n/2 \rceil`$ mẫu `normal` (đảm bảo phủ các góc khuất để giữ $`A_{\mathrm{cov}}`$ cao) với $`\lfloor n/2 \rfloor`$ mẫu `uniform` (tăng số mặt nhìn thấy đồng thời ở vùng thoáng), sau đó hoán vị ngẫu nhiên theo `seed`.

**Loại bỏ ứng viên nằm trong vật thể (`is_inside_mesh`):** với mesh khép kín (watertight — mọi cạnh vô hướng kề một số chẵn tam giác), điểm $`\mathbf{p} \in \Omega_{\mathrm{solid}}`$ khi tia xuất phát từ $`\mathbf{p}`$ ra vô cùng cắt $`\mathcal{M}`$ một số lẻ lần (định lý Jordan–Brouwer). Để tránh sai số khi tia sượt qua cạnh hoặc đỉnh, mã bắn 3 tia đơn vị có tỷ số tọa độ vô tỷ qua BVH và kết luận nằm trong vật thể theo biểu quyết đa số ($`\ge 2/3`$ tia có số giao điểm lẻ), kết hợp lọc khoảng cách an toàn `clearance` bằng `cKDTree`. Với bề mặt hở đáy (như địa hình `solarPlant.stl`), hàm chuyển sang kiểm tra tích vô hướng có dấu $`(\mathbf{p} - \mathbf{c}_{f^*}) \cdot \mathbf{n}_{f^*} \lt 0`$ trong lân cận bề mặt.

### 4.2 Giản lược mesh bằng Quadric Error Metric (`geometry/mesh.py`)

Khi nạp mô hình lớn với `target_faces < |F|`, nhóm tự cài thuật toán thu gọn cạnh theo sai số bậc hai **Garland–Heckbert QEM (1997)**. Phương trình mặt phẳng của tam giác $`f`$ là $`\mathbf{n}_f^\top \mathbf{x} + d_f = 0`$ với $`d_f = -\mathbf{n}_f^\top \mathbf{v}_{f,0}`$, biểu diễn bởi vector $`\mathbf{p}_f = (\mathbf{n}_f^\top, d_f)^\top \in \mathbb{R}^4`$. Quadric cơ sở có trọng số diện tích của mặt $`f`$ là $`\mathbf{K}_f = a_f \mathbf{p}_f \mathbf{p}_f^\top \in \mathbb{R}^{4 \times 4}`$, và quadric tích lũy tại đỉnh $`i`$ là $`\mathbf{Q}_i = \sum_{f \ni i} \mathbf{K}_f`$ (cộng thêm quadric mặt phẳng biên vuông góc cho các cạnh biên hở).

Khi co rút cạnh $`(i, j)`$ về một đỉnh mới $`\mathbf{v} \in \mathbb{R}^3`$ với tọa độ thuần nhất $`\tilde{\mathbf{v}} = (\mathbf{v}^\top, 1)^\top \in \mathbb{R}^4`$, tổng bình phương khoảng cách có trọng số từ $`\mathbf{v}`$ tới các mặt phẳng gốc kề $`i, j`$ được xấp xỉ bởi dạng toàn phương đối xứng $`\mathbf{Q} = \mathbf{Q}_i + \mathbf{Q}_j \in \mathbb{R}^{4 \times 4}`$ (với khối đầu $`\mathbf{A} \in \mathbb{R}^{3 \times 3}`$, vector $`\mathbf{b} \in \mathbb{R}^3`$ và vô hướng $`c \in \mathbb{R}`$):

```math
\mathbf{Q} = \mathbf{Q}_i + \mathbf{Q}_j = \begin{bmatrix} \mathbf{A} & \mathbf{b} \\ \mathbf{b}^\top & c \end{bmatrix}, \quad \Delta(\mathbf{v}) = \tilde{\mathbf{v}}^\top \mathbf{Q} \tilde{\mathbf{v}} = \mathbf{v}^\top \mathbf{A} \mathbf{v} + 2\mathbf{b}^\top \mathbf{v} + c.
```

Nếu $`\lvert \det(\mathbf{A}) \rvert \gt 10^{-9}`$, điểm dừng $`\nabla_{\mathbf{v}}\Delta(\mathbf{v}^*) = \mathbf{0}`$ giải đóng từ hệ $`3 \times 3`$ $`\mathbf{A}\mathbf{v}^* = -\mathbf{b}`$ bằng quy tắc Cramer (nếu $`\mathbf{v}^*`$ suy biến hoặc văng xa đoạn nối, chọn cực tiểu trong $`\{\mathbf{v}_i, \mathbf{v}_j, \frac{1}{2}(\mathbf{v}_i + \mathbf{v}_j)\}`$). Các cạnh được quản lý trong **lazy binary min-heap** theo khóa $`\Delta(\mathbf{v}^*)`$, chỉ chấp nhận phép co khi mọi tam giác kề giữ diện tích dương và không lật pháp tuyến ($`\mathbf{n}_f' \cdot \mathbf{n}_f \ge \cos\theta_{\mathrm{flip}}`$). Với mesh thô trên $`15.000`$ mặt (như `MBS.obj` gốc $`85.352`$ mặt), bước tiền xử lý gom cụm đỉnh Rossignac–Borrel $`O(n)`$ đưa mesh về cỡ trung gian trước khi tinh chỉnh bằng QEM.

## 5. Ray casting với BVH và phân tích độ phức tạp

### 5.1 Cấu trúc SAH-BVH và duyệt mặt sóng tia (`geometry/bvh.py`)

Để tăng tốc Kiểm tra 4, `geometry/bvh.py` dựng cây nhị phân hộp bao trục **AABB Bounding Volume Hierarchy (BVH)** từ trên xuống với kích thước lá $`L = 8`$. Tại mỗi nút trong có hộp bao $`B_P`$, các trọng tâm tam giác được chia vào 8 thùng đều nhau dọc trục tọa độ dài nhất và chọn mặt cắt tối ưu theo **Surface Area Heuristic (SAH)** (MacDonald & Booth, 1990):

```math
C_{\mathrm{SAH}}(B_L, B_R) = 1 + \frac{\mathrm{SA}(B_L)}{\mathrm{SA}(B_P)} \lvert F_L \rvert + \frac{\mathrm{SA}(B_R)}{\mathrm{SA}(B_P)} \lvert F_R \rvert,
```

trong đó $`\mathrm{SA}(B) = 2(\Delta x \Delta y + \Delta y \Delta z + \Delta z \Delta x)`$ là diện tích toàn phần hộp chữ nhật $`B`$. Nếu mọi nhát cắt SAH đều không giảm chi phí so với nút lá ($`C_{\mathrm{SAH}} \ge \lvert F_P \rvert`$) hoặc các trọng tâm trùng nhau, thuật toán dùng `argpartition` chia đôi theo trung vị.

Khi truy vấn che khuất cho $`R`$ tia (`any_hit_before`), thay vì lặp tuần tự từng tia bằng Python, mã duyệt cây theo **mặt sóng tia hoạt động** `(node_id, active_rays)` theo từng gói $`P_{\mathrm{pkt}} = 16.384`$ tia: phép kiểm tra giao đoạn thẳng – AABB (slab test) và phép giao Möller–Trumbore ở lá được vector hóa trên mảng tia còn sống, đồng thời loại tức thì mọi tia vừa tìm thấy vật chắn khỏi mặt sóng trước khi xét nhánh anh em (early-exit).

### 5.2 Độ phức tạp thời gian và bộ nhớ

Đặt $`n = \lvert F \rvert`$ là số tam giác, $`m = \lvert V \rvert`$ là số ứng viên, $`\lvert E \rvert \le 3n`$ là số cạnh, $`R \le n \cdot m`$ là số tia thực sự bắn ở Kiểm tra 4, và $`\mathrm{nnz} \le R`$ là số phần tử bằng $`1`$ trong $`\mathrm{Vis}`$.

| Thành phần | Thời gian kỳ vọng / cân bằng | Thời gian xấu nhất | Bộ nhớ | Cấu trúc dữ liệu |
| :---- | :---- | :---- | :---- | :---- |
| Nạp & hàn đỉnh STL/OBJ | $`O(n \log n)`$ | $`O(n \log n)`$ | $`O(n)`$ | Mảng khóa đỉnh lượng tử hóa + sắp xếp từ điển |
| Giản lược QEM ($`C \le n`$ phép co) | $`O(n \log n)`$ (khi bậc đỉnh bị chặn $`d_{\max} = O(1)`$) | $`O(n^2 \log n)`$ (khi một đỉnh gộp thành tâm bậc $`O(n)`$) | $`O(n)`$ | Lazy binary min-heap + danh sách mặt kề đỉnh |
| Dựng cây SAH-BVH (8 thùng) | $`O(n \log n)`$ (cây cân bằng độ sâu $`O(\log n)`$) | $`O(n^2)`$ (khi SAH chia cực lệch $`1 : n-1`$ nhiều tầng) | $`O(n)`$ ($`\le 2\lceil n/L \rceil - 1`$ nút) | Mảng phẳng liên tiếp (`bbox_min`, `bbox_max`, `left`, `right`, `tri_order`) |
| Kiểm tra 1–3 (theo lô $`B = 256`$) | $`O(n \cdot m)`$ | $`O(n \cdot m)`$ | $`O(n \cdot B)`$ | Tensor NumPy kích thước $`n \times B`$ |
| Kiểm tra 4 **không có BVH** | $`\Theta(R \cdot n)`$ | $`O(n^2 m)`$ | $`O(n)`$ | Duyệt phẳng toàn bộ $`n`$ tam giác Möller–Trumbore |
| Kiểm tra 4 **có SAH-BVH** | $`O(R \log n)`$ | $`O(R \cdot n)`$ (khi mọi hộp bao AABB chồng khít nhau) | $`O(n + \min(R, P_{\mathrm{pkt}}))`$ | Cây nhị phân AABB + ngăn xếp mặt sóng gói $`P_{\mathrm{pkt}}`$ |
| Lưu trữ ma trận $`\mathrm{Vis}`$ (CSR) | — | — | $`\Theta(n + \mathrm{nnz})`$ | `scipy.sparse.csr_matrix` (`int8` data + `int32` indices, indptr) |

**So sánh bộ nhớ ma trận thưa và đặc:** bảng đặc $`\{0, 1\}^{n \times m}`$ tốn $`n \cdot m`$ byte, trong khi ma trận thưa CSR tốn $`1 \cdot \mathrm{nnz} + 4 \cdot \mathrm{nnz} + 4(n + 1) = 5\,\mathrm{nnz} + 4(n + 1)`$ byte. Vì mỗi tư thế camera chỉ nhìn thấy một vùng bề mặt cục bộ hướng về nó, mật độ $`\rho = \mathrm{nnz} / (n \cdot m)`$ trên các công trình thực tế chỉ đạt khoảng 0,25% đến 2,5%, giúp CSR giảm hàng chục lần bộ nhớ lưu trữ.

## 6. Thực nghiệm

### 6.1 Thiết lập và nguồn dữ liệu

* **Môi trường chạy (`results/tv1/env.json`, mã ở commit `4b60dad`):** macOS arm64 (Apple Silicon), Python 3.14.7, NumPy 2.5.5, SciPy 1.18.1, chạy đơn luồng. Tái lập toàn bộ bằng lệnh:
  `python -m geometry.study all --config configs/geometry_study.json --out results/tv1`
* **Quy chuẩn đo:** thời gian thực thi lấy trung vị 3 lần chạy liên tiếp khi **tắt** `tracemalloc`; bộ nhớ đỉnh đo ở lượt chạy riêng có bật `tracemalloc` (theo `.agents/skills/verification-before-completion`). Mọi thí nghiệm ngẫu nhiên chạy đủ **30 seed cố định (`0..29`)**, báo cáo **trung vị `[Q1; Q3]`** và kiểm định cặp **Wilcoxon signed-rank hai phía kèm hiệu chỉnh Holm**.
* **Bộ mesh thử nghiệm (`data/meshes/`):** gồm 3 công trình tổng hợp khép kín (`l_building` 448 mặt, `u_building` 608 mặt có sân trong lõm, `bridge` 1.296 mặt có trụ gầm cầu) và **2 công trình benchmark thực tế từ hai bài báo gốc**: `BigBen.stl` (526 mặt, cao 95,9 m, nguyên bản từ `ethz-asl/StructuralInspectionPlanner` của Bircher et al. 2016) và `mbs_3k.stl` (2.499 mặt, dài 100,8 m, thu gọn từ `MBS.obj` 85.352 mặt của tổ hợp Marina Bay Sands trong `HKUST-Aerial-Robotics/FC-Planner`, ICRA 2024). Camera mặc định: frustum chữ nhật $`90^\circ \times 60^\circ`$, $`\theta_{\max} = 60^\circ`$, tầm nhìn $`[1.0, 12.0]\,\mathrm{m}`$ ($`[1.5, 18.0]\,\mathrm{m}`$ cho hai công trình lớn `big_ben` và `mbs`).

### 6.2 Kiểm chứng độ phức tạp: BVH so với vét cạn và bộ nhớ CSR

Bảng 1 đo trên họ hình trụ có nắp khi tăng $`n = \lvert F \rvert`$ từ 144 lên 3.078 ở cố định $`m = \lvert V \rvert = 200`$ (`results/tv1/scaling_faces.csv`).

**Bảng 1.** So sánh SAH-BVH và vét cạn (Brute-force) theo số mặt $`n`$ ($`m = 200`$, trung vị 3 lần chạy).

| Số mặt $`n`$ | Số tia $`R`$ | Vét cạn: thời gian (s) | Vét cạn: phép thử tam giác / tia | BVH: thời gian tổng (s) | BVH: dựng cây (s) | BVH: nút thăm / tia | BVH: phép thử tam giác / tia | Tăng tốc thời gian | Giảm phép thử tam giác | Bộ nhớ đỉnh BVH / Vét cạn (MB) |
| ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| 144 | 1.379 | 0,0073 | 144,0 | 0,0043 | 0,0009 | 4,87 | 3,14 | 1,7x | 45,9x | 2,38 / 6,29 |
| 196 | 1.835 | 0,0118 | 196,0 | 0,0046 | 0,0011 | 5,30 | 2,93 | 2,6x | 66,8x | 3,21 / 8,52 |
| 378 | 3.332 | 0,0393 | 378,0 | 0,0095 | 0,0024 | 7,99 | 3,87 | 4,1x | 97,7x | 6,10 / 16,31 |
| 770 | 6.853 | 0,1473 | 770,0 | 0,0191 | 0,0047 | 10,12 | 4,87 | 7,7x | 158,2x | 12,41 / 33,16 |
| 1.540 | 13.296 | 0,5662 | 1.540,0 | 0,0506 | 0,0108 | 13,15 | 4,93 | 11,2x | 312,1x | 24,85 / 66,22 |
| 3.078 | 26.210 | 1,9253 | 3.078,0 | 0,0848 | 0,0185 | 16,07 | 5,61 | **22,7x** | **548,8x** | 49,58 / 132,23 |

**Đối chiếu hệ số góc hồi quy log–log (`results/tv1/scaling_fits.json`) với lý thuyết:**
* **Theo số mặt $`n`$ (cố định $`m = 200`$, nên số tia $`R \propto n`$):** số phép thử tam giác mỗi tia của vét cạn có hệ số góc đúng bằng **1,000** ($`R^2 = 1.000`$), kéo theo tổng thời gian vét cạn tăng bậc hai với hệ số góc **1,842** ($`R^2 = 1.000`$, khớp $`\Theta(R \cdot n) = \Theta(n^2)`$). Ngược lại, với SAH-BVH, số phép thử tam giác mỗi tia chỉ tăng nhẹ từ 3,14 lên 5,61 (hệ số góc log–log đạt **0,212**, phù hợp tốc độ tăng dưới đa thức $`O(\log n)`$), nên tổng thời gian BVH tăng gần tuyến tính theo $`n`$ với hệ số góc **1,036** ($`R^2 = 0.991`$, khớp $`O(n \log n)`$). Ở $`n = 3.078`$, BVH giảm **548,8 lần** số phép giao tam giác và chạy nhanh hơn **22,7 lần**.
* **Theo số ứng viên $`m \in \{100, \dots, 3.200\}`$ trên `mbs` ($`n = 2.499`$, `scaling_views.csv`):** số lượt thăm nút BVH tăng tuyến tính theo $`m`$ với hệ số góc **1,045** ($`R^2 = 0.999`$) và thời gian tính tăng với hệ số góc **0,892** ($`R^2 = 0.991`$). Ở $`m = 3.200`$ ($`7.996.800`$ cặp), mật độ ma trận $`\mathrm{Vis}`$ chỉ là **0,282%** ($`\mathrm{nnz} = 22.555`$): lưu dạng CSR chỉ tốn **119,9 KB** so với **7.809,4 KB** của ma trận đặc (nhỏ hơn **65,1 lần**).

### 6.3 Profiling và phễu lọc 4 kiểm tra (`results/tv1/profiling.json`)

Chạy `cProfile` trên `mbs` ($`n = 2.499`$ mặt, $`m = 800`$ ứng viên, tổng cộng $`1.999.200`$ cặp $`(f, v)`$):
* **Phân rã thời gian từng bước (tổng 0,194 s):** nạp mesh 2,6 ms (1,3%), dựng SAH-BVH 899 nút 18,6 ms (9,6%), sinh 800 ứng viên kèm loại điểm trong vật thể 12,3 ms (6,3%, loại 26 mẫu rơi vào lòng tháp), và tính ma trận `visibility_matrix` 160,9 ms (82,8%).
* **Hiệu quả của phễu lọc 4 bước:** từ $`1.999.200`$ cặp ban đầu, Kiểm tra 1 (tầm xa) giữ lại $`114.599`$ cặp (**5,73%**); Kiểm tra 2 (frustum $`90^\circ \times 60^\circ`$) giảm còn $`34.391`$ cặp (**1,72%**); Kiểm tra 3 (góc tới $`\le 60^\circ`$) giảm còn đúng **9.008 tia (0,45%)**. Nhờ đặt Kiểm tra 4 ở cuối, **99,55% số cặp đã bị loại bằng đại số tuyến tính $`O(1)`$ trước khi bắn tia**. Trong 9.008 tia bắn đi, BVH phát hiện **3.396 tia (37,7%)** bị che khuất bởi ba tòa tháp và sàn SkyPark của Marina Bay Sands, để lại $`\mathrm{nnz} = 5.612`$ (0,28%).
* **Điểm nghẽn bên trong `visibility_matrix` (`cProfile`):** `bvh.any_hit_before` chiếm **82,7%** thời gian tích lũy (riêng hàm giao tam giác `_moller_trumbore_any` chiếm 57,0% tích lũy, chủ yếu ở `np.cross` 38,2% và `c_einsum` 7,0%), còn toàn bộ Kiểm tra 1–3 cộng lại chỉ chiếm **17,3%**. Điều này xác nhận Kiểm tra 4 là nút cổ chai tính toán duy nhất của tầng hình học.

### 6.4 Ablation chiến lược lấy mẫu và số ứng viên $`m = \lvert V \rvert`$ (30 seed)

Bảng 2 tổng hợp trung vị `[Q1; Q3]` trên 30 seed tại $`m = 300`$ (`results/tv1/ablation_summary.csv`), và Bảng 3 trình bày kiểm định cặp Wilcoxon sau hiệu chỉnh Holm (`results/tv1/ablation_tests.csv`). Cột $`k_{95\%}`$ là số viewpoint greedy cần để phủ $`95\%`$ diện tích phủ được $`A_{\mathrm{cov}}`$.

**Bảng 2.** So sánh ba chiến lược sinh ứng viên ở $`m = 300`$, 30 seed (trung vị `[Q1; Q3]`).

| Mesh ($`n`$) | Chiến lược | Diện tích phủ được $`A_{\mathrm{cov}} / A`$ (%) | Số mặt TB / viewpoint | $`k_{95\%}`$ trên $`A_{\mathrm{cov}}`$ | Thời gian (ms) |
| :---- | :---- | :---- | ----: | :---- | ----: |
| `l_building` (448) | `normal` | 100,00 `[99,78; 100,00]` | 10,89 | 26,0 `[25,0; 28,0]` | 7,8 |
| `l_building` (448) | `uniform` | 99,78 `[99,39; 100,00]` | 10,31 | 26,0 `[25,2; 26,8]` | 13,2 |
| `l_building` (448) | `hybrid` | 100,00 `[99,78; 100,00]` | 10,85 | 26,0 `[25,2; 27,0]` | 13,6 |
| `u_building` (608) | `normal` | **99,26** `[98,73; 99,67]` | 10,81 | 39,0 `[37,0; 40,8]` | 10,5 |
| `u_building` (608) | `uniform` | 95,39 `[94,45; 96,34]` | 10,13 | 40,0 `[38,0; 42,0]` | 16,9 |
| `u_building` (608) | `hybrid` | **99,18** `[98,68; 99,67]` | 10,67 | **37,0** `[36,2; 39,0]` | 18,9 |
| `bridge` (1.296) | `normal` | **100,00** `[100,00; 100,00]` | 49,51 | 18,0 `[17,0; 19,0]` | 44,5 |
| `bridge` (1.296) | `uniform` | 99,89 `[99,72; 99,98]` | 50,16 | 18,5 `[18,0; 19,8]` | 42,3 |
| `bridge` (1.296) | `hybrid` | **100,00** `[100,00; 100,00]` | 50,30 | **17,0** `[16,2; 17,0]` | 49,0 |
| `big_ben` (526) | `normal` | **90,64** `[89,18; 91,60]` | 4,15 | 93,0 `[91,2; 95,0]` | 15,1 |
| `big_ben` (526) | `uniform` | 85,28 `[83,49; 86,81]` | 3,33 | 84,0 `[81,2; 88,0]` (\*) | 15,1 |
| `big_ben` (526) | `hybrid` | 88,29 `[86,98; 89,46]` | 3,74 | 90,5 `[87,2; 92,8]` | 15,5 |
| `mbs_1k` (1.000) | `normal` | **72,68** `[71,37; 74,14]` | 3,44 | 105,5 `[102,2; 106,8]` | 25,8 |
| `mbs_1k` (1.000) | `uniform` | 69,90 `[67,61; 71,64]` | 4,11 | 92,0 `[90,0; 96,0]` (\*) | 27,5 |
| `mbs_1k` (1.000) | `hybrid` | 72,13 `[69,91; 74,33]` | 3,78 | 99,0 `[96,2; 100,0]` | 27,8 |

*(\*) Lưu ý khi đọc $`k_{95\%}`$ ở `big_ben` và `mbs_1k` với $`m = 300`$: `uniform` có $`A_{\mathrm{cov}}`$ thấp hơn đáng kể nên ngưỡng $`0.95 A_{\mathrm{cov}}`$ nhỏ hơn; không được kết luận `uniform` cần ít viewpoint hơn khi $`A_{\mathrm{cov}}`$ chưa bão hòa.*

**Bảng 3.** Kiểm định Wilcoxon bắt cặp theo seed kèm hiệu chỉnh Holm (15 phép thử mỗi metric, $`m = 300`$).

| Công trình | Cặp so sánh | Chênh lệch trung vị $`\Delta(A_{\mathrm{cov}} / A)`$ (%) | $`p_{\mathrm{Holm}}`$ ($`A_{\mathrm{cov}}`$) | Chênh lệch trung vị $`\Delta k_{95\%}`$ | $`p_{\mathrm{Holm}}`$ ($`k_{95\%}`$) |
| :---- | :---- | ----: | ----: | ----: | ----: |
| `u_building` | `normal` vs `uniform` | **+3,45** | $`2.24 \times 10^{-5}`$ | −1,5 | 0,231 |
| `u_building` | `hybrid` vs `uniform` | **+3,54** | $`2.24 \times 10^{-5}`$ | **−1,5** | $`2.93 \times 10^{-3}`$ |
| `u_building` | `hybrid` vs `normal` | −0,16 | 1,000 | −1,5 | 0,415 |
| `bridge` | `hybrid` vs `uniform` | **+0,07** | $`4.21 \times 10^{-4}`$ | **−2,0** | $`4.16 \times 10^{-4}`$ |
| `bridge` | `hybrid` vs `normal` | 0,00 | 0,692 | **−1,0** | 0,047 |
| `big_ben` | `normal` vs `uniform` | **+5,52** | $`2.79 \times 10^{-8}`$ | +9,0 (\*) | $`5.80 \times 10^{-5}`$ |
| `big_ben` | `hybrid` vs `uniform` | **+3,68** | $`1.40 \times 10^{-5}`$ | +6,0 (\*) | $`3.07 \times 10^{-3}`$ |
| `mbs_1k` | `normal` vs `uniform` | **+3,41** | $`9.90 \times 10^{-4}`$ | +12,0 (\*) | $`2.84 \times 10^{-5}`$ |

**Nhận xét thiết kế từ ablation:**
1. **Về độ phủ tối đa $`A_{\mathrm{cov}} / A`$:** trên mọi công trình có hốc lõm (sân trong chữ U, gầm cầu `bridge`, tháp `big_ben`, khe giữa 3 tháp `mbs_1k`), `normal` vượt `uniform` có ý nghĩa thống kê rất mạnh sau hiệu chỉnh Holm (+3,4% đến +5,5%, $`p_{\mathrm{Holm}} \le 9.90 \times 10^{-4}`$), vì lấy mẫu đều trong hộp bao hiếm khi rơi đúng vị trí lẫn hướng nhìn chui vào lòng sân hẹp hay gầm cầu.
2. **Về sự kết hợp `hybrid`:** trên `u_building` và `bridge` (nơi cả `normal` và `hybrid` đều đạt $`A_{\mathrm{cov}} \ge 99.2\%`$), `hybrid` giữ nguyên độ phủ của `normal` ($`p_{\mathrm{Holm}} \ge 0.69`$, không khác biệt) nhưng giảm có ý nghĩa số viewpoint $`k_{95\%}`$ so với cả `uniform` ($`p_{\mathrm{Holm}} = 2.93 \times 10^{-3}`$ trên `u_building`, $`4.16 \times 10^{-4}`$ trên `bridge`) lẫn `normal` ($`p_{\mathrm{Holm}} = 0.047`$ trên `bridge`). Tương tự khi tăng $`m = 800`$ trên `big_ben` (cả ba đều đạt $`A_{\mathrm{cov}} \gt 99.2\%`$), `hybrid` đạt $`A_{\mathrm{cov}} = 99.61\%`$ cao nhất đồng thời giảm $`k_{95\%}`$ xuống 83,0 so với 85,0 của `normal`. Vì vậy **`hybrid` được chọn làm chế độ mặc định khuyến nghị** khi $`m \ge 300`$.
3. **Độ nhạy theo số ứng viên $`m \in \{100, 200, 300, 500, 800\}`$:** trên `l_building` và `u_building`, $`A_{\mathrm{cov}}`$ bão hòa gần 100% từ $`m = 300`$ đến $`500`$, trong khi $`k_{95\%}`$ giảm đơn điệu từ 29,5 ($`m = 200`$) xuống 22,5 ($`m = 800`$) trên `l_building` nhờ tập ứng viên giàu góc nhìn chồng lấn hơn. Với công trình cao 95,9 m như `big_ben`, cần $`m \ge 500`$ để $`A_{\mathrm{cov}}`$ vượt 97% (51,7% ở $`m = 100 \to`$ 88,3% ở $`m = 300 \to`$ 97,2% ở $`m = 500 \to`$ 99,6% ở $`m = 800`$).

### 6.5 Thực nghiệm giản lược 6 mức trên hai mesh thực tế (`results/tv1/simplification.csv`)

**Bảng 4.** Ảnh hưởng của giản lược QEM 6 mức trên `BigBen.stl` và `mbs_3k.stl` ($`m = 400`$, `hybrid`, 30 seed).

| Công trình | Số mặt sau QEM | Diện tích bề mặt ($`\mathrm{m}^2`$) | Tỷ lệ bảo toàn diện tích (%) | Thời gian QEM (ms) | Thời gian tính $`\mathrm{Vis}`$ (ms) | $`\mathrm{nnz}(\mathrm{Vis})`$ trung vị | $`A_{\mathrm{cov}} / A`$ (%) | $`k_{95\%}`$ trung vị `[Q1; Q3]` |
| :---- | ----: | ----: | ----: | ----: | ----: | ----: | ----: | :---- |
| `big_ben` | 526 (gốc) | 4.219,7 | 100,00 | 0,0 | 14,91 | 1.492,5 | 93,76 | 93,0 `[89,2; 97,0]` |
| `big_ben` | 400 | 4.217,7 | 99,95 | 9,8 | 11,26 | 1.130,0 | 93,43 | 87,0 `[85,2; 89,8]` |
| `big_ben` | 300 | 4.201,2 | 99,56 | 14,4 | 8,92 | 854,5 | 94,00 | 81,0 `[78,0; 84,0]` |
| `big_ben` | **200** | 4.159,9 | **98,58** | 15,9 | **5,72** | 583,5 | 95,16 | 70,5 `[68,0; 72,8]` |
| `big_ben` | 140 | 4.133,5 | 97,96 | 18,0 | 4,17 | 422,5 | 95,51 | 61,0 `[60,0; 63,0]` |
| `big_ben` | 89 | 4.039,2 | 95,72 | 19,0 | 2,67 | 308,0 | 96,77 | 47,0 `[45,2; 49,0]` |
| `mbs` | 2.499 (gốc) | 8.787,7 | 100,00 | 0,0 | 67,35 | 3.524,5 | 78,68 | 141,0 `[139,0; 145,0]` |
| `mbs` | 1.599 | 8.689,5 | 98,88 | 59,6 | 44,71 | 2.283,0 | 79,98 | 124,5 `[118,2; 126,8]` |
| `mbs` | **1.000** | 8.516,5 | **96,91** | 78,9 | **27,19** | 1.504,5 | 80,70 | 112,0 `[109,0; 115,0]` |
| `mbs` | 599 | 8.305,0 | 94,51 | 90,8 | 16,16 | 962,5 | 83,30 | 96,0 `[91,5; 99,0]` |
| `mbs` | 348 | 7.823,6 | 89,03 | 99,7 | 9,43 | 611,0 | 84,38 | 81,5 `[78,2; 83,8]` |
| `mbs` | 200 | 7.414,4 | 84,37 | 114,0 | 5,28 | 396,5 | 86,21 | 67,0 `[65,2; 69,8]` |

**Nhận xét:** QEM giữ hình dạng tổng thể rất tốt tới điểm gãy (knee point) khoảng 200 đến 300 mặt trên `big_ben` (giữ trên 98,5% diện tích, giảm 2,6 lần thời gian tính $`\mathrm{Vis}`$) và 600 đến 1.000 mặt trên `mbs` (giữ 94,5% đến 96,9% diện tích, giảm 2,5 đến 4,2 lần thời gian tính $`\mathrm{Vis}`$ và đưa kích thước bài toán vào vùng giải chính xác được của ILP ở TV2). Khi ép xuống dưới 350 mặt trên `mbs`, các chi tiết dầm nối mảnh giữa ba tòa tháp bị co sập làm diện tích hụt trên 10%, khiến bài toán phủ đánh giá quá lạc quan ($`k_{95\%}`$ giảm giả tạo xuống 67,0).

## 7. Hạn chế của tầng hình học và hướng ghép nối

* **Kiểm tra visibility tại trọng tâm mặt:** một mặt tam giác rất lớn sau giản lược quá mạnh có thể nhìn thấy ở trọng tâm nhưng bị che ở một góc đỉnh. Giữ kích thước mặt vừa phải (600 đến 2.500 mặt) hạn chế sai số rời rạc này mà vẫn chạy dưới 0,2 s.
* **Chưa ghép chi phí đường bay ở bước sinh mẫu:** `geometry/` đánh giá chất lượng ứng viên qua $`A_{\mathrm{cov}}`$ và $`k_{95\%}`$; tác động lên độ dài tour cuối cùng sẽ được đo đầy đủ khi chạy runner tích hợp của TV4 cùng `setcover/`, `routing/`, `tsp/` và `bircher/`.

## 8. Tài liệu tham khảo của phần này

* Bircher, A., Alexis, K., Burri, M., Oettershagen, P., Omari, S., Mantel, T., & Siegwart, R. (2015). Structural inspection path planning via iterative viewpoint resampling with application to aerial robotics. *IEEE ICRA 2015*, pp. 6423–6430.
* Bircher, A. et al. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization for aerial robots. *Autonomous Robots*, 40(6), 1059–1078.
* Feng, C., Li, H., Gao, F., Shen, S., & Zhou, B. (2024). FC-Planner: A skeleton-guided planning framework for fast aerial coverage of complex 3D scenes. *IEEE ICRA 2024* (arXiv:2309.13882).
* Möller, T., & Trumbore, B. (1997). Fast, minimum storage ray-triangle intersection. *Journal of Graphics Tools*, 2(1), 21–28.
* MacDonald, J. D., & Booth, K. S. (1990). Heuristics for ray tracing using space subdivision. *The Visual Computer*, 6(3), 153–166.
* Garland, M., & Heckbert, P. S. (1997). Surface simplification using quadric error metrics. *ACM SIGGRAPH 1997*, pp. 209–216.
* Chvátal, V. (1979). A greedy heuristic for the set-covering problem. *Mathematics of Operations Research*, 4(3), 233–235.
