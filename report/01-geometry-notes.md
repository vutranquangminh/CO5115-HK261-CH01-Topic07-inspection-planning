# Mô hình hóa bài toán, hình học và visibility

TV1: Nguyễn Hoàng Việt (`NHViet03`). Mã nguồn: `interfaces.py`, `geometry/` (`mesh.py`, `camera.py`, `bvh.py`, `candidates.py`, `visibility.py`, `cache.py`, `study.py`), `tests/fixtures/visibility_6x4.py`, `tests/test_geometry.py`, `configs/geometry_study.json`, `data/meshes/`.

Trạng thái: bản nháp kèm số liệu thực nghiệm của tầng hình học (`geometry/`) trên 4 mesh benchmark, sinh từ ba lệnh ở Mục 6.1. Mọi bảng số trong Mục 6 được sinh bằng `python -m geometry.report_tables results/tv1` từ các tệp CSV của lần chạy, không nhập tay. Phần kết luận toàn cục của cả báo cáo sẽ được ghép sau khi tích hợp kết quả từ `setcover/` (TV2), `tsp/` + `bircher/` (TV3), `routing/` + `experiments/` (TV4) và `extensions/` (TV5).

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

**Bất biến và tính đúng:** mỗi bước lọc chỉ loại các cặp vi phạm điều kiện cần tương ứng; ở Kiểm tra 4, dung sai tọa độ tỷ cự $`\varepsilon_b = 10^{-7}`$ giữ cho tia đi đúng qua cạnh chung giữa hai tam giác tường không bị lọt khe số học dấu phẩy động, trong khi cận trên $`t \lt d - \varepsilon_{\mathrm{target}}`$ và điều kiện $`f' \neq f`$ đảm bảo mặt đích $`f`$ và các mặt kề chung cạnh không tự che trọng tâm $`\mathbf{c}_f`$. Các unit test dùng đáp án biết trước: `test_frustum_edge_is_at_half_the_field_of_view` đặt mặt đúng trên và dưới biên nửa góc mở (tan 45° × 5 m = 5 m và tan 30° × 5 m ≈ 2,887 m), `test_a_wall_between_camera_and_face_occludes_it` dựng một bức tường thật chắn, cạnh, phía trên và phía sau mặt, `test_bvh_occlusion_matches_an_independent_oracle_on_bigben` so BVH với một cài đặt Möller–Trumbore độc lập trên BigBen, và `test_bvh_matches_bruteforce_on_real_stl_mesh` kiểm chứng ma trận từ SAH-BVH trùng khít với vét cạn (`(vis_bvh != vis_bf).nnz == 0`). Khi nhân đôi tan của nửa góc mở thì 4 test thất bại, và khi thay QEM bằng co cạnh về trung điểm thì `test_qem_keeps_the_corners_and_edges_of_a_box` thất bại.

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

**Loại bỏ ứng viên nằm trong vật thể (`is_inside_mesh`):** cả 4 mesh benchmark đều không khép kín (cạnh biên và cạnh non-manifold: BigBen 12 và 0, hoa_hakanaia 11 và 0, mbs_3k 325 và 48, solarPlant 556 và 0, tức tấm mỏng), nên phép đếm số giao điểm chẵn lẻ của một tia (định lý Jordan–Brouwer) không dùng được. Mã dùng **winding number tổng quát** (Jacobson và cộng sự, 2013): với điểm $`\mathbf{p}`$, đặt $`\mathbf{a}, \mathbf{b}, \mathbf{c}`$ là vector từ $`\mathbf{p}`$ tới ba đỉnh của tam giác $`f`$ thì góc đặc có dấu là

```math
\Omega_f(\mathbf{p}) = 2\,\mathrm{atan2}\big(\mathbf{a} \cdot (\mathbf{b} \times \mathbf{c}),\; \lVert\mathbf{a}\rVert\lVert\mathbf{b}\rVert\lVert\mathbf{c}\rVert + (\mathbf{a} \cdot \mathbf{b})\lVert\mathbf{c}\rVert + (\mathbf{b} \cdot \mathbf{c})\lVert\mathbf{a}\rVert + (\mathbf{c} \cdot \mathbf{a})\lVert\mathbf{b}\rVert\big), \qquad w(\mathbf{p}) = \frac{1}{4\pi} \sum_{f \in F} \Omega_f(\mathbf{p}).
```

$`w = 1`$ bên trong vật đặc kín có pháp tuyến hướng ra, $`w = 0`$ bên ngoài, và $`w`$ vẫn gần 0 hoặc 1 khi mesh có lỗ nhỏ. Điểm nằm trong vật thể khi $`w \gt 0{,}5`$. Chi phí $`O(P \cdot n)`$ cho $`P`$ điểm, tính theo khối $`P \times n`$ để giới hạn bộ nhớ. Kiểm chứng bằng điểm lệch 5 cm so với trọng tâm mỗi mặt (`python -m geometry.study inside`, `results/tv1/inside_check.csv`, mọi mặt của mesh): điểm lệch ra phía ngoài bị coi là trong ở 0,00%, 0,00%, 0,00% và 0,12% số mặt của `hoa_hakanaia`, `BigBen`, `solarPlant`, `mbs_3k`; điểm lệch vào phía trong được coi là trong ở 100,00%, 100,00%, 27,34% và 86,95% số mặt. `solarPlant` là tấm mỏng hở nên gần như không có phần trong ($`w \approx 0{,}5`$ sát tấm), và phép thử chỉ có tác dụng với 3 mesh còn lại.

**Mặt đất và tính khả thi với routing:** ứng viên phải có $`z \ge z_{\min}`$, mặc định `z_min = "auto"` là đỉnh thấp nhất của mesh cộng `clearance`, cùng định nghĩa mặt đất với `routing.build_voxels(ground="auto")`; `z_min = None` bỏ ràng buộc cho vật thể lơ lửng. Tham số `is_free(points) -> bool` nhận thêm một vị từ khả thi, ví dụ `voxels.is_free` của `routing/`: đề xuất bị loại được thay bằng đề xuất mới (vị từ rẻ chạy trước phép tính winding number), nên kết quả luôn đúng $`n`$ ứng viên khả thi thay vì bị lọc bớt sau đó. Số ứng viên theo diện tích: `candidate_count(mesh, density, floor) = max(floor, ceil(density · A))`.

**Mặt trùng và mẫu số của độ phủ:** `load_mesh` chỉ bỏ bản sao **cùng chiều** của một mặt. Hai mặt cùng ba đỉnh nhưng ngược chiều (vách hoặc cánh mỏng, `mbs_3k.stl` có 25 cặp) được giữ cả hai vì mỗi phía phải được kiểm tra riêng; hai mặt này triệt tiêu nhau trong winding number. Mẫu số $`A`$ của mọi tỷ lệ độ phủ là tổng diện tích mọi mặt còn lại, tính cả hai phía của cặp đó.

### 4.2 Giản lược mesh bằng Quadric Error Metric (`geometry/mesh.py`)

Khi nạp mô hình lớn với `target_faces < |F|`, nhóm tự cài thuật toán thu gọn cạnh theo sai số bậc hai **Garland–Heckbert QEM (1997)**. Phương trình mặt phẳng của tam giác $`f`$ là $`\mathbf{n}_f^\top \mathbf{x} + d_f = 0`$ với $`d_f = -\mathbf{n}_f^\top \mathbf{v}_{f,0}`$, biểu diễn bởi vector $`\mathbf{p}_f = (\mathbf{n}_f^\top, d_f)^\top \in \mathbb{R}^4`$. Quadric cơ sở có trọng số diện tích của mặt $`f`$ là $`\mathbf{K}_f = a_f \mathbf{p}_f \mathbf{p}_f^\top \in \mathbb{R}^{4 \times 4}`$, và quadric tích lũy tại đỉnh $`i`$ là $`\mathbf{Q}_i = \sum_{f \ni i} \mathbf{K}_f`$ (cộng thêm quadric mặt phẳng biên vuông góc cho các cạnh biên hở).

Khi co rút cạnh $`(i, j)`$ về một đỉnh mới $`\mathbf{v} \in \mathbb{R}^3`$ với tọa độ thuần nhất $`\tilde{\mathbf{v}} = (\mathbf{v}^\top, 1)^\top \in \mathbb{R}^4`$, tổng bình phương khoảng cách có trọng số từ $`\mathbf{v}`$ tới các mặt phẳng gốc kề $`i, j`$ được xấp xỉ bởi dạng toàn phương đối xứng $`\mathbf{Q} = \mathbf{Q}_i + \mathbf{Q}_j \in \mathbb{R}^{4 \times 4}`$ (với khối đầu $`\mathbf{A} \in \mathbb{R}^{3 \times 3}`$, vector $`\mathbf{b} \in \mathbb{R}^3`$ và vô hướng $`c \in \mathbb{R}`$):

```math
\mathbf{Q} = \mathbf{Q}_i + \mathbf{Q}_j = \begin{bmatrix} \mathbf{A} & \mathbf{b} \\ \mathbf{b}^\top & c \end{bmatrix}, \quad \Delta(\mathbf{v}) = \tilde{\mathbf{v}}^\top \mathbf{Q} \tilde{\mathbf{v}} = \mathbf{v}^\top \mathbf{A} \mathbf{v} + 2\mathbf{b}^\top \mathbf{v} + c.
```

Nếu $`\lvert \det(\mathbf{A}) \rvert \gt 10^{-9}`$, điểm dừng $`\nabla_{\mathbf{v}}\Delta(\mathbf{v}^*) = \mathbf{0}`$ giải đóng từ hệ $`3 \times 3`$ $`\mathbf{A}\mathbf{v}^* = -\mathbf{b}`$ bằng quy tắc Cramer (nếu $`\mathbf{v}^*`$ suy biến hoặc văng xa đoạn nối, chọn cực tiểu trong $`\{\mathbf{v}_i, \mathbf{v}_j, \frac{1}{2}(\mathbf{v}_i + \mathbf{v}_j)\}`$). Các cạnh được quản lý trong **lazy binary min-heap** theo khóa $`\Delta(\mathbf{v}^*)`$, chỉ chấp nhận phép co khi mọi tam giác kề giữ diện tích dương và không lật pháp tuyến ($`\mathbf{n}_f' \cdot \mathbf{n}_f \ge \cos\theta_{\mathrm{flip}}`$). Phép co cạnh không kiểm tra điều kiện liên kết (link condition) nên không bảo đảm giữ nguyên topology. `mbs_3k.stl` được giản lược từ `MBS.obj` (85.352 mặt) bằng một phiên bản trước của hàm này (có thêm bước gom cụm đỉnh, nay đã xóa vì không mesh nào trong repo còn dùng); `MBS.obj` không nằm trong repo nên không dựng lại được.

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
| Dựng cây SAH-BVH (8 thùng) | $`O(n \log n)`$ (cây cân bằng độ sâu $`O(\log n)`$) | $`O(n^2)`$ (khi SAH chia cực lệch $`1 : n-1`$ nhiều tầng) | $`O(n)`$ ($`\le 2n - 1`$ nút; 899 nút cho $`n = 2.499`$ mặt trên `mbs`) | Mảng phẳng liên tiếp (`bbox_min`, `bbox_max`, `left`, `right`, `tri_order`) |
| Kiểm tra 1–3 (theo lô $`B = 256`$) | $`O(n \cdot m)`$ | $`O(n \cdot m)`$ | $`O(n \cdot B)`$ | Tensor NumPy kích thước $`n \times B`$ |
| Kiểm tra 4 **không có BVH** | $`\Theta(R \cdot n)`$ | $`O(n^2 m)`$ | $`O(n)`$ | Duyệt phẳng toàn bộ $`n`$ tam giác Möller–Trumbore |
| Kiểm tra 4 **có SAH-BVH** | $`O(R \log n)`$ | $`O(R \cdot n)`$ (khi mọi hộp bao AABB chồng khít nhau) | $`O(n + \min(R, P_{\mathrm{pkt}}))`$ | Cây nhị phân AABB + ngăn xếp mặt sóng gói $`P_{\mathrm{pkt}}`$ |
| Lưu trữ ma trận $`\mathrm{Vis}`$ (CSR) | — | — | $`\Theta(n + \mathrm{nnz})`$ | `scipy.sparse.csr_matrix` (`int8` data + `int32` indices, indptr) |

**So sánh bộ nhớ ma trận thưa và đặc:** bảng đặc $`\{0, 1\}^{n \times m}`$ tốn $`n \cdot m`$ byte, trong khi ma trận thưa CSR tốn $`1 \cdot \mathrm{nnz} + 4 \cdot \mathrm{nnz} + 4(n + 1) = 5\,\mathrm{nnz} + 4(n + 1)`$ byte. Vì mỗi tư thế camera chỉ nhìn thấy một vùng bề mặt cục bộ hướng về nó, mật độ $`\rho = \mathrm{nnz} / (n \cdot m)`$ trên các công trình thực tế chỉ đạt khoảng 0,25% đến 2,5%, giúp CSR giảm hàng chục lần bộ nhớ lưu trữ.

## 6. Thực nghiệm

### 6.1 Thiết lập và nguồn dữ liệu

* **Môi trường chạy (`results/tv1/env.json`):** macOS-27.3-arm64-arm-64bit-Mach-O, Python 3.14.7, NumPy 2.5.5, SciPy 1.18.1, chạy đơn luồng; `env.json` ghi cả commit (`be632c7`) và việc cây làm việc có sạch không (`dirty = false`). `env.json` là của lệnh `all`, mỗi lệnh khác ghi `env_<lệnh>.json` riêng. Tái lập bằng:
  `python -m geometry.study density --config configs/pipeline.yaml --out results/tv1 --seeds 10`,
  `python -m geometry.study all --config configs/geometry_study.json --out results/tv1`,
  `python -m geometry.study validate --config configs/pipeline.yaml --out results/tv1`,
  `python -m geometry.study inside --config configs/pipeline.yaml --out results/tv1` và
  `python -m geometry.report_tables results/tv1`.
* **Quy chuẩn đo:** thời gian thực thi lấy trung vị 3 lần chạy liên tiếp khi **tắt** `tracemalloc`; bộ nhớ đỉnh đo ở lượt chạy riêng có bật `tracemalloc` (theo `.agents/skills/verification-before-completion`). Thí nghiệm ngẫu nhiên của ablation chạy đủ **30 seed cố định (`0..29`)** (mật độ ứng viên được chọn trên 10 seed tuning `100..109`, tách khỏi seed báo cáo), báo cáo **trung vị `[Q1; Q3]`** và kiểm định cặp **Wilcoxon signed-rank hai phía chính xác kèm hiệu chỉnh Holm** (`experiments/stats.py`, có xử lý các cặp bằng nhau).
* **Bộ mesh thử nghiệm (`data/meshes/`):** 4 mesh benchmark từ hai bài báo gốc, cùng bộ với `configs/pipeline.yaml`: `BigBen.stl` (526 mặt, 17,6 × 17,7 × 95,9 m, từ `ethz-asl/StructuralInspectionPlanner`), `solarPlant.stl` (278 mặt, 86,7 × 56,3 × 2,4 m, tấm mỏng hở), `hoa_hakanaia.stl` (225 mặt, 8,4 × 5,2 × 19,5 m) và `mbs_3k.stl` (2.499 mặt, giữ nguyên sau `load_mesh`; 100,8 × 26,3 × 49,1 m; thu gọn từ `MBS.obj` 85.352 mặt của `HKUST-Aerial-Robotics/FC-Planner`). Các mesh tổng hợp khép kín (`l_building`, `u_building`, `bridge`, hộp, trụ) chỉ còn là fixture của unit test và họ hình trụ của Bảng 1.
* **Camera và khả thi:** mục 6.2, 6.3 dùng camera của `geometry_study.json` (frustum $`90^\circ \times 60^\circ`$, $`\theta_{\max} = 60^\circ`$, $`[1{,}0;\, 12{,}0]\,\mathrm{m}`$). Mục 6.4, 6.5 đọc camera, lưới voxel (độ phân giải 2,0 m, bán kính an toàn 0,4 m, mặt đất tự động), $`\tau = 0{,}95`$ và mật độ ứng viên từ `configs/pipeline.yaml`, nên ứng viên được sinh đúng như trong một lần chạy pipeline. Mục 6.6 dùng camera $`[1{,}5;\, 18{,}0]\,\mathrm{m}`$ và 400 ứng viên `hybrid` không qua lưới voxel.

### 6.2 Kiểm chứng độ phức tạp: BVH so với vét cạn và bộ nhớ CSR

Bảng 1 đo trên họ hình trụ có nắp khi tăng $`n = \lvert F \rvert`$ từ 144 lên 3.078 ở cố định $`m = \lvert V \rvert = 200`$ (`results/tv1/scaling_faces.csv`).

**Bảng 1.** So sánh SAH-BVH và vét cạn (Brute-force) theo số mặt $`n`$ ($`m = 200`$, trung vị 3 lần chạy).

| Số mặt $`n`$ | Số tia $`R`$ | Vét cạn: thời gian (s) | Vét cạn: phép thử tam giác / tia | BVH: thời gian tổng (s) | BVH: dựng cây (s) | BVH: nút thăm / tia | BVH: phép thử tam giác / tia | Tăng tốc thời gian | Giảm phép thử tam giác | Bộ nhớ đỉnh BVH / Vét cạn (MB) |
| ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| 144 | 1.257 | 0,0070 | 144,0 | 0,0039 | 0,0007 | 6,19 | 4,13 | 1,8x | 34,9x | 2,40 / 6,29 |
| 196 | 1.674 | 0,0115 | 196,0 | 0,0049 | 0,0012 | 6,66 | 3,87 | 2,3x | 50,6x | 3,27 / 8,53 |
| 378 | 3.453 | 0,0407 | 378,0 | 0,0103 | 0,0025 | 9,69 | 4,80 | 4,0x | 78,8x | 6,19 / 16,35 |
| 770 | 7.130 | 0,1634 | 770,0 | 0,0206 | 0,0048 | 11,90 | 5,85 | 7,9x | 131,7x | 12,56 / 33,23 |
| 1.540 | 14.499 | 0,6545 | 1.540,0 | 0,0434 | 0,0097 | 15,21 | 5,77 | 15,1x | 267,1x | 25,11 / 66,42 |
| 3.078 | 29.930 | 2,2720 | 3.078,0 | 0,0926 | 0,0189 | 17,77 | 6,25 | 24,5x | 492,2x | 50,11 / 132,77 |

**Đối chiếu hệ số góc hồi quy log–log (`results/tv1/scaling_fits.json`) với lý thuyết:**
* **Theo số mặt $`n`$ (cố định $`m = 200`$, nên số tia $`R \propto n`$):** số phép thử tam giác mỗi tia của vét cạn có hệ số góc **1,000** ($`R^2 = 1,000`$), kéo theo tổng thời gian vét cạn tăng bậc hai với hệ số góc **1,914** ($`R^2 = 1,000`$), khớp $`\Theta(R \cdot n) = \Theta(n^2)`$. Với SAH-BVH, số phép thử tam giác mỗi tia chỉ tăng từ 4,13 lên 6,25 (hệ số góc **0,157** ($`R^2 = 0,886`$); $`R^2`$ thấp hơn các đường khác, nguyên nhân chưa được kiểm chứng) và số nút thăm mỗi tia có hệ số góc **0,357** ($`R^2 = 0,982`$), tức tăng dưới tuyến tính, phù hợp với $`O(\log n)`$; tổng thời gian BVH tăng gần tuyến tính với hệ số góc **1,043** ($`R^2 = 0,999`$), phù hợp với $`O(n \log n)`$. Ở $`n = 3.078`$, BVH giảm **492,2 lần** số phép giao tam giác và chạy nhanh hơn **24,5 lần**.
* **Theo số ứng viên $`m \in \{100, \dots, 3.200\}`$ trên `mbs` ($`n = 2.499`$, `scaling_views.csv`):** số lượt thăm nút BVH tăng tuyến tính theo $`m`$ với hệ số góc **0,993** ($`R^2 = 0,999`$) và thời gian tính tăng với hệ số góc **0,874** ($`R^2 = 0,988`$). Ở $`m = 3.200`$ ($`7.996.800`$ cặp), mật độ ma trận $`\mathrm{Vis}`$ chỉ là **0,329%** ($`\mathrm{nnz} = 26.348`$): lưu dạng CSR chỉ tốn **138,4 KB** so với **7.809,4 KB** của ma trận đặc (nhỏ hơn **56,4 lần**).

### 6.3 Profiling và phễu lọc 4 kiểm tra (`results/tv1/profiling.json`)

Chạy `cProfile` trên `mbs` ($`n = 2.499`$ mặt, $`m = 800`$ ứng viên `hybrid`, tổng cộng $`1.999.200`$ cặp $`(f, v)`$):
* **Phân rã thời gian từng bước (tổng 0,418 s):** nạp mesh 2,9 ms (0,7%), dựng SAH-BVH 899 nút 17,5 ms (4,2%), sinh 800 ứng viên kèm loại điểm trong vật thể và dưới đất 244,0 ms (58,4%, 160 trong 3200 đề xuất rơi vào lòng công trình), và tính ma trận `visibility_matrix` 153,6 ms (36,8%). Bước sinh ứng viên (gồm phép winding number) chậm hơn bước tính $`\mathrm{Vis}`$ ở cỡ này; chưa tách riêng phần winding number.
* **Hiệu quả của phễu lọc 4 bước:** từ $`1.999.200`$ cặp ban đầu, Kiểm tra 1 (tầm xa) giữ lại $`110.657`$ cặp (**5,54%**); Kiểm tra 2 (frustum $`90^\circ \times 60^\circ`$) giảm còn $`32.635`$ cặp (**1,63%**); Kiểm tra 3 (góc tới $`\le 60^\circ`$) giảm còn đúng **9.120 tia (0,46%)**. Nhờ đặt Kiểm tra 4 ở cuối, **99,54% số cặp đã bị loại bằng đại số tuyến tính $`O(1)`$ trước khi bắn tia**. Trong 9.120 tia bắn đi, BVH phát hiện **2.774 tia (30,4%)** bị che khuất, để lại $`\mathrm{nnz} = 6.346`$ (0,32%).
* **Điểm nghẽn bên trong `visibility_matrix` (`cProfile`):** `bvh.any_hit_before` chiếm **82,6%** thời gian tích lũy (riêng hàm giao tam giác `_moller_trumbore_any` chiếm 56,9% tích lũy, chủ yếu ở `np.cross` 38,2%), còn toàn bộ Kiểm tra 1–3 cộng lại chỉ chiếm khoảng **17,4%**. Kiểm tra 4 là nút cổ chai của riêng `visibility_matrix`.

### 6.4 Mật độ ứng viên: vì sao độ phủ thấp, và bao nhiêu ứng viên là đủ

Câu hỏi: với cùng camera và lưới voxel của `configs/pipeline.yaml`, cần bao nhiêu ứng viên trên mỗi $`\mathrm{m}^2`$ bề mặt ($`\rho`$) để $`A_{\mathrm{cov}} / A`$ ngừng tăng? Mỗi mesh được sinh $`m = \max(150, \lceil \rho A \rceil)`$ ứng viên `normal` khả thi (`candidate_count`, cùng sàn với pipeline) trên 10 seed **tuning** `100..109`, tách khỏi seed báo cáo `0..29`, rồi giải Set Cover mục tiêu $`\tau = 0{,}95`$ bằng greedy và ILP của `setcover/` với ngân sách 10 s (`results/tv1/density_summary.csv`).

**Bảng 2.** Độ phủ được và kích thước Set Cover theo mật độ ứng viên (trung vị `[Q1; Q3]` trên 10 seed tuning). Cận dưới là cận đối ngẫu của HiGHS, có cả ở lần chạy hết giờ.

| Mesh | $`\rho`$ (ứng viên / $`\mathrm{m}^2`$) | $`m`$ | $`A_{\mathrm{cov}} / A`$ (%) | $`k_{95\%}`$ greedy | $`k_{95\%}`$ ILP | ILP chứng minh tối ưu | Cận dưới ILP | Trạng thái ILP | Thời gian ILP (s) |
| :---- | ----: | ----: | :---- | ----: | ----: | ----: | ----: | :---- | ----: |
| `hoa_hakanaia` | 0,05 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,11 |
| `hoa_hakanaia` | 0,10 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,11 |
| `hoa_hakanaia` | 0,15 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,13 |
| `hoa_hakanaia` | 0,20 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,11 |
| `hoa_hakanaia` | 0,30 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,11 |
| `hoa_hakanaia` | 0,40 | 150 | 99,57 `[99,57; 100,00]` | 14,0 | 13,0 | 10/10 | 13,0 | optimal:10 | 0,11 |
| `hoa_hakanaia` | 0,60 | 204 | 99,78 `[99,57; 100,00]` | 14,0 | 12,5 | 10/10 | 12,5 | optimal:10 | 0,16 |
| `BigBen` | 0,05 | 211 | 83,89 `[83,71; 85,58]` | 83,0 | 81,5 | 10/10 | 81,5 | optimal:10 | 0,05 |
| `BigBen` | 0,10 | 422 | 96,55 `[95,79; 97,41]` | 88,5 | 83,0 | 10/10 | 83,0 | optimal:10 | 0,15 |
| `BigBen` | 0,15 | 633 | 99,20 `[98,83; 99,33]` | 84,5 | 78,0 | 10/10 | 78,0 | optimal:10 | 0,28 |
| `BigBen` | 0,20 | 844 | 99,55 `[99,32; 99,78]` | 80,0 | 73,5 | 10/10 | 73,5 | optimal:10 | 0,57 |
| `BigBen` | 0,30 | 1.266 | 100,00 `[99,86; 100,00]` | 75,0 | 67,5 | 10/10 | 67,5 | optimal:10 | 0,80 |
| `BigBen` | 0,40 | 1.688 | 100,00 `[99,87; 100,00]` | 72,5 | 64,5 | 10/10 | 64,5 | optimal:10 | 4,34 |
| `BigBen` | 0,60 | 2.532 | 100,00 `[100,00; 100,00]` | 67,0 | 60,5 | 9/10 | 60,0 | optimal:9; time_limit:1 | 7,20 |
| `solarPlant` | 0,05 | 150 | 96,94 `[96,49; 97,75]` | 39,5 | 38,0 | 10/10 | 38,0 | optimal:10 | 0,02 |
| `solarPlant` | 0,10 | 150 | 96,94 `[96,49; 97,75]` | 39,5 | 38,0 | 10/10 | 38,0 | optimal:10 | 0,02 |
| `solarPlant` | 0,15 | 169 | 96,94 `[96,49; 97,75]` | 39,5 | 37,0 | 10/10 | 37,0 | optimal:10 | 0,04 |
| `solarPlant` | 0,20 | 225 | 99,64 `[99,01; 99,64]` | 40,5 | 36,0 | 10/10 | 36,0 | optimal:10 | 0,06 |
| `solarPlant` | 0,30 | 337 | 100,00 `[99,64; 100,00]` | 36,5 | 33,0 | 10/10 | 33,0 | optimal:10 | 0,18 |
| `solarPlant` | 0,40 | 449 | 100,00 `[100,00; 100,00]` | 36,0 | 32,0 | 10/10 | 32,0 | optimal:10 | 0,29 |
| `solarPlant` | 0,60 | 673 | 100,00 `[100,00; 100,00]` | 34,0 | 30,0 | 10/10 | 30,0 | optimal:10 | 0,35 |
| `mbs_3k` | 0,05 | 440 | 80,40 `[79,93; 81,14]` | 133,0 | 129,0 | 10/10 | 129,0 | optimal:10 | 0,25 |
| `mbs_3k` | 0,10 | 879 | 89,26 `[88,84; 89,67]` | 148,5 | 140,0 | 10/10 | 140,0 | optimal:10 | 0,42 |
| `mbs_3k` | 0,15 | 1.319 | 92,27 `[91,85; 92,43]` | 152,5 | 142,5 | 10/10 | 142,5 | optimal:10 | 0,91 |
| `mbs_3k` | 0,20 | 1.758 | 94,00 `[93,14; 94,29]` | 151,5 | 139,0 | 10/10 | 139,0 | optimal:10 | 1,39 |
| `mbs_3k` | 0,30 | 2.637 | 95,73 `[95,48; 96,20]` | 153,0 | 139,0 | 6/10 | 137,0 | optimal:6; time_limit:4 | 7,04 |
| `mbs_3k` | 0,40 | 3.516 | 96,34 `[95,99; 96,93]` | 148,0 | 134,0 | 1/10 | 132,0 | optimal:1; time_limit:9 | 10,01 |
| `mbs_3k` | 0,60 | 5.273 | 97,41 `[97,29; 97,51]` | 142,5 | 129,0 | 0/10 | 125,5 | time_limit:10 | 10,01 |

**Quy tắc chọn $`\rho`$ (đặt trước khi chạy):** gọi tập chứng minh được là các $`\rho`$ mà ILP chứng minh tối ưu trong ngân sách ở mọi seed tuning của mọi mesh. Lấy $`\rho`$ bão hòa (nhỏ nhất mà khi nhân đôi thì trung vị $`A_{\mathrm{cov}} / A`$ tăng dưới 1 điểm phần trăm trên cả 4 mesh) **nếu chính nó nằm trong tập đó**; nếu không thì lấy phần tử lớn nhất của tập; tập rỗng thì không chọn. Việc chứng minh không đơn điệu theo $`\rho`$ nên phải xét đúng giá trị được chọn.

**Kết quả:**
1. **Không có $`\rho`$ nào thỏa quy tắc bão hòa.** `mbs_3k` vẫn tăng 1,68 điểm từ $`\rho = 0{,}3`$ lên $`0{,}6`$ (từ 95,73% lên 97,41%), trong khi `BigBen` đạt 100,0% ở $`\rho = 0{,}3`$.
2. **Tập chứng minh được là $`\{0,05, 0,10, 0,15, 0,20\}`$**, giới hạn bởi `mbs_3k` (6/10 ở 0,3; 1/10 ở 0,4). Vì vậy **$`\rho = 0,20`$** (sàn $`m \ge 150`$) được ghi vào `configs/pipeline.yaml`. Đây là **heuristic**, không phải một giá trị được bảo đảm: một lần chạy trước trên seed `0..9` (mã còn xóa 50 mặt của `mbs_3k`) chỉ chứng minh được 8/10 ở $`\rho = 0{,}2`$.
3. **Kiểm lại trên đúng cấu hình pipeline và 30 seed báo cáo** (`validate`, Bảng 2b): ILP chứng minh tối ưu ở cả 30 seed của cả 4 mesh. Bước này chỉ báo cáo, không dùng để chọn lại $`\rho`$.

**Bảng 2b.** Cấu hình pipeline trên 30 seed báo cáo (`results/tv1/validation_summary.csv`). $`\tau`$ tính trên diện tích phủ được, nên cột "phủ toàn bộ bề mặt" là $`\tau \cdot A_{\mathrm{cov}} / A`$, mức tối thiểu trên toàn bộ diện tích mà một lời giải đạt mục tiêu có được.

| Mesh | $`m`$ | $`A_{\mathrm{cov}} / A`$ (%) | Phủ toàn bộ bề mặt ở $`\tau`$ (%) | $`k_{95\%}`$ greedy | $`k_{95\%}`$ ILP | ILP chứng minh tối ưu |
| :---- | ----: | :---- | ----: | ----: | ----: | ----: |
| `hoa_hakanaia` | 150 | 99,16 `[98,66; 99,57]` | 94,2 | 14,0 | 13,0 | 30/30 |
| `BigBen` | 844 | 99,56 `[99,35; 99,76]` | 94,6 | 80,0 | 73,0 | 30/30 |
| `solarPlant` | 225 | 98,92 `[98,56; 99,64]` | 94,0 | 39,0 | 35,5 | 30/30 |
| `mbs_3k` | 1.758 | 94,24 `[93,94; 94,65]` | 89,5 | 150,0 | 139,0 | 30/30 |

4. **Độ phủ toàn cục thấp trước đây là do số ứng viên:** các lần chạy tích hợp ngày 21/12 báo cáo trung vị 55,53% trên `BigBen` và 36,00% trên `mbs_3k` ở $`\tau = 0{,}95`$. Ở $`\rho = 0{,}05`$ ($`m = 211`$ trên `BigBen`) $`A_{\mathrm{cov}} / A`$ mới đạt 83,9%, còn ở $`\rho = 0{,}2`$ đạt 99,6%. Các lần chạy cũ dùng mesh và bộ lọc khác nên chỉ so sánh được về bậc độ lớn.
5. **Greedy dùng nhiều viewpoint hơn ILP trên cả 4 mesh:** ở $`\rho = 0{,}2`$, trung vị $`k_{95\%}`$ của greedy so với ILP là 14,0 so với 13,0 trên `hoa_hakanaia`, 80,0 so với 73,5 trên `BigBen`, 40,5 so với 36,0 trên `solarPlant`, 151,5 so với 139,0 trên `mbs_3k`. Khoảng cách này là lý do cần ILP để có cận dưới và gap.

### 6.5 Ablation chiến lược lấy mẫu (30 seed)

Ba chiến lược `normal`, `uniform`, `hybrid` chạy trên 4 mesh benchmark với cùng camera, lưới voxel, $`\tau`$ và số ứng viên $`m`$ của mục 6.4 (`results/tv1/ablation_runs.csv`, 360 lần chạy). Bảng 3 là trung vị `[Q1; Q3]` trên 30 seed, Bảng 4 là kiểm định cặp Wilcoxon signed-rank chính xác sau hiệu chỉnh Holm trên ba cặp chiến lược của mỗi (mesh, đại lượng); cột "số cặp khác nhau" là số seed mà hai chiến lược cho giá trị khác nhau (các cặp bằng nhau không đóng góp vào kiểm định). $`k_{95\%}`$ là số viewpoint greedy cần để phủ $`95\%`$ **của diện tích phủ được của chính chiến lược đó**: so $`k_{95\%}`$ chỉ có nghĩa khi $`A_{\mathrm{cov}}`$ gần nhau.

**Bảng 3.** So sánh ba chiến lược sinh ứng viên, 30 seed (trung vị `[Q1; Q3]`).

| Mesh | Chiến lược | $`m`$ | Diện tích phủ được $`A_{\mathrm{cov}} / A`$ (%) | Số mặt TB / viewpoint | $`k_{95\%}`$ (greedy) | Tỷ lệ nhận (%) | Thời gian (ms) |
| :---- | :---- | ----: | :---- | ----: | :---- | ----: | ----: |
| `hoa_hakanaia` | `normal` | 150 | 99,16 `[98,66; 99,57]` | 16,20 | 14,0 `[14,0; 15,0]` | 33,3 | 8,3 |
| `hoa_hakanaia` | `uniform` | 150 | 99,56 `[99,13; 99,90]` | 14,81 | 13,0 `[13,0; 14,0]` | 20,0 | 7,9 |
| `hoa_hakanaia` | `hybrid` | 150 | 99,59 `[99,26; 100,00]` | 15,69 | 14,0 `[13,0; 14,0]` | 25,0 | 8,5 |
| `BigBen` | `normal` | 844 | 99,56 `[99,35; 99,76]` | 5,06 | 80,0 `[77,2; 81,0]` | 33,3 | 37,7 |
| `BigBen` | `uniform` | 844 | 99,88 `[99,78; 100,00]` | 5,44 | 73,0 `[71,2; 74,8]` | 20,0 | 39,0 |
| `BigBen` | `hybrid` | 844 | 99,94 `[99,75; 100,00]` | 5,23 | 76,0 `[75,0; 77,8]` | 25,0 | 38,7 |
| `solarPlant` | `normal` | 225 | 98,92 `[98,56; 99,64]` | 6,94 | 39,0 `[37,0; 40,8]` | 26,6 | 7,7 |
| `solarPlant` | `uniform` | 225 | 92,81 `[90,75; 94,88]` | 3,43 | 47,5 `[46,0; 49,0]` | 20,0 | 6,7 |
| `solarPlant` | `hybrid` | 225 | 98,20 `[97,58; 98,56]` | 5,24 | 42,0 `[40,2; 44,0]` | 22,8 | 7,2 |
| `mbs_3k` | `normal` | 1.758 | 94,24 `[93,94; 94,65]` | 8,82 | 150,0 `[148,2; 154,0]` | 33,3 | 494,7 |
| `mbs_3k` | `uniform` | 1.758 | 95,38 `[95,16; 95,83]` | 13,50 | 147,5 `[144,0; 150,0]` | 16,9 | 473,7 |
| `mbs_3k` | `hybrid` | 1.758 | 95,44 `[95,18; 95,78]` | 11,13 | 148,0 `[146,2; 151,0]` | 22,4 | 483,3 |

**Bảng 4.** Kiểm định Wilcoxon bắt cặp theo seed kèm hiệu chỉnh Holm (chênh lệch trung vị là giá trị của chiến lược đứng trước trừ chiến lược đứng sau).

| Mesh | Đại lượng | Cặp | Chênh lệch trung vị | Số cặp khác nhau | $`p`$ | $`p_{\mathrm{Holm}}`$ | Khác biệt ($`\alpha = 0{,}05`$) |
| :---- | :---- | :---- | ----: | ----: | ----: | ----: | :---- |
| `hoa_hakanaia` | $`A_{\mathrm{cov}}`$ | `normal` vs `uniform` | -0,38 | 28 | 9.30e-02 | 1.86e-01 | không |
| `hoa_hakanaia` | $`A_{\mathrm{cov}}`$ | `normal` vs `hybrid` | -0,44 | 26 | 1.64e-03 | 4.91e-03 | có |
| `hoa_hakanaia` | $`A_{\mathrm{cov}}`$ | `uniform` vs `hybrid` | -0,01 | 24 | 9.95e-02 | 1.86e-01 | không |
| `hoa_hakanaia` | $`k_{95\%}`$ | `normal` vs `uniform` | 1,00 | 20 | 1.02e-03 | 3.07e-03 | có |
| `hoa_hakanaia` | $`k_{95\%}`$ | `normal` vs `hybrid` | 0,50 | 18 | 2.92e-03 | 5.84e-03 | có |
| `hoa_hakanaia` | $`k_{95\%}`$ | `uniform` vs `hybrid` | 0,00 | 17 | 2.23e-01 | 2.23e-01 | không |
| `BigBen` | $`A_{\mathrm{cov}}`$ | `normal` vs `uniform` | -0,26 | 30 | 7.91e-05 | 1.58e-04 | có |
| `BigBen` | $`A_{\mathrm{cov}}`$ | `normal` vs `hybrid` | -0,35 | 30 | 4.97e-05 | 1.49e-04 | có |
| `BigBen` | $`A_{\mathrm{cov}}`$ | `uniform` vs `hybrid` | 0,00 | 23 | 5.01e-01 | 5.01e-01 | không |
| `BigBen` | $`k_{95\%}`$ | `normal` vs `uniform` | 7,00 | 30 | 1.12e-08 | 3.35e-08 | có |
| `BigBen` | $`k_{95\%}`$ | `normal` vs `hybrid` | 3,00 | 29 | 5.36e-07 | 1.07e-06 | có |
| `BigBen` | $`k_{95\%}`$ | `uniform` vs `hybrid` | -3,00 | 27 | 8.97e-06 | 8.97e-06 | có |
| `solarPlant` | $`A_{\mathrm{cov}}`$ | `normal` vs `uniform` | 6,47 | 30 | 1.86e-09 | 5.59e-09 | có |
| `solarPlant` | $`A_{\mathrm{cov}}`$ | `normal` vs `hybrid` | 0,90 | 30 | 6.19e-03 | 6.19e-03 | có |
| `solarPlant` | $`A_{\mathrm{cov}}`$ | `uniform` vs `hybrid` | -4,86 | 30 | 1.86e-09 | 5.59e-09 | có |
| `solarPlant` | $`k_{95\%}`$ | `normal` vs `uniform` | -9,00 | 30 | 5.59e-09 | 1.68e-08 | có |
| `solarPlant` | $`k_{95\%}`$ | `normal` vs `hybrid` | -3,00 | 28 | 6.02e-05 | 6.02e-05 | có |
| `solarPlant` | $`k_{95\%}`$ | `uniform` vs `hybrid` | 6,00 | 30 | 1.30e-08 | 2.61e-08 | có |
| `mbs_3k` | $`A_{\mathrm{cov}}`$ | `normal` vs `uniform` | -1,20 | 30 | 2.61e-08 | 7.82e-08 | có |
| `mbs_3k` | $`A_{\mathrm{cov}}`$ | `normal` vs `hybrid` | -1,36 | 30 | 2.61e-08 | 7.82e-08 | có |
| `mbs_3k` | $`A_{\mathrm{cov}}`$ | `uniform` vs `hybrid` | -0,12 | 30 | 8.71e-01 | 8.71e-01 | không |
| `mbs_3k` | $`k_{95\%}`$ | `normal` vs `uniform` | 3,50 | 27 | 1.83e-04 | 5.49e-04 | có |
| `mbs_3k` | $`k_{95\%}`$ | `normal` vs `hybrid` | 3,00 | 28 | 2.06e-02 | 4.12e-02 | có |
| `mbs_3k` | $`k_{95\%}`$ | `uniform` vs `hybrid` | -1,00 | 29 | 2.35e-01 | 2.35e-01 | không |

**Nhận xét từ ablation:**
1. **Không chiến lược nào thắng ở mọi mesh.** Trên `BigBen`, `uniform` và `hybrid` không khác nhau về $`A_{\mathrm{cov}}`$ (99,88% và 99,94%, $`p_{\mathrm{Holm}} = 0,50`$), cả hai cao hơn `normal` (99,56%), và `uniform` có $`k_{95\%}`$ nhỏ nhất (73,0 so với 80,0 của `normal`, $`p_{\mathrm{Holm}} = 3,35 \times 10^{-8}`$). Trên `solarPlant` thì ngược lại: `normal` đạt 98,92% còn `uniform` chỉ 92,81% ($`p_{\mathrm{Holm}} = 5,59 \times 10^{-9}`$). Nguyên nhân của chênh lệch theo mesh chưa được kiểm chứng riêng.
2. **`normal` có $`A_{\mathrm{cov}}`$ thấp nhất ở 3 trong 4 mesh** (`hoa_hakanaia`, `BigBen`, `mbs_3k`). Trên `mbs_3k`, `uniform` và `hybrid` không khác nhau ở cả $`A_{\mathrm{cov}}`$ ($`p_{\mathrm{Holm}} = 0,87`$) lẫn $`k_{95\%}`$ ($`p_{\mathrm{Holm}} = 0,24`$), còn `normal` cần nhiều viewpoint hơn cả hai (trung vị 150,0).
3. **`hybrid` không bao giờ có $`A_{\mathrm{cov}}`$ thấp nhất, và không lệch xa chiến lược tốt nhất:** thua chiến lược tốt nhất tối đa 0,72 điểm phần trăm $`A_{\mathrm{cov}}`$ và 3,0 viewpoint $`k_{95\%}`$ trên 4 mesh. Đây là lý do để giữ `hybrid` làm lựa chọn mặc định khi chưa biết hình dạng công trình, một nhận định thiết kế dựa trên 4 mesh chứ không phải một kiểm định riêng. `configs/pipeline.yaml` hiện dùng `normal`, chế độ có $`A_{\mathrm{cov}}`$ thấp nhất ở 3 trong 4 mesh; đổi sang `hybrid` cần chạy lại mục 6.4.

### 6.6 Thực nghiệm giản lược 6 mức trên hai mesh thực tế (`results/tv1/simplification.csv`)

**Bảng 5.** Ảnh hưởng của giản lược QEM 6 mức trên `BigBen.stl` và `mbs_3k.stl` ($`m = 400`$ ứng viên `hybrid`, 30 seed, camera $`[1{,}5;\, 18{,}0]\,\mathrm{m}`$, không qua lưới voxel).

| Mesh | Số mặt sau QEM | Diện tích ($`\mathrm{m}^2`$) | Bảo toàn diện tích (%) | Thời gian QEM (ms) | Thời gian $`\mathrm{Vis}`$ (ms) | $`\mathrm{nnz}`$ trung vị | $`A_{\mathrm{cov}} / A`$ (%) | $`k_{95\%}`$ `[Q1; Q3]` |
| :---- | ----: | ----: | ----: | ----: | ----: | ----: | ----: | :---- |
| `big_ben` | 526 | 4.219,7 | 100,00 | 0,0 | 15,36 | 1.698,0 | 95,96 | 91,0 `[89,2; 94,0]` |
| `big_ben` | 400 | 4.217,7 | 99,95 | 11,1 | 11,88 | 1.300,0 | 95,76 | 86,5 `[83,0; 89,0]` |
| `big_ben` | 300 | 4.201,2 | 99,56 | 14,3 | 9,17 | 965,0 | 95,84 | 79,5 `[77,0; 83,0]` |
| `big_ben` | 200 | 4.159,9 | 98,58 | 16,5 | 6,07 | 670,0 | 96,55 | 69,5 `[66,2; 72,0]` |
| `big_ben` | 140 | 4.133,5 | 97,96 | 18,4 | 4,42 | 491,0 | 97,11 | 59,0 `[57,2; 60,8]` |
| `big_ben` | 89 | 4.039,2 | 95,72 | 20,6 | 2,83 | 359,5 | 98,22 | 45,0 `[44,0; 48,0]` |
| `mbs` | 2.499 | 8.787,7 | 100,00 | 0,0 | 69,81 | 4.042,5 | 82,60 | 147,5 `[144,0; 148,8]` |
| `mbs` | 1.599 | 8.689,5 | 98,88 | 64,0 | 46,35 | 2.665,5 | 83,80 | 126,0 `[122,5; 128,8]` |
| `mbs` | 998 | 8.514,8 | 96,89 | 83,2 | 28,22 | 1.751,5 | 84,99 | 113,0 `[110,0; 116,0]` |
| `mbs` | 597 | 8.302,6 | 94,48 | 104,5 | 16,50 | 1.117,0 | 87,70 | 98,0 `[96,0; 102,0]` |
| `mbs` | 348 | 7.823,6 | 89,03 | 102,4 | 9,87 | 718,0 | 89,05 | 84,0 `[81,2; 86,8]` |
| `mbs` | 200 | 7.414,4 | 84,37 | 109,4 | 5,57 | 464,5 | 90,67 | 67,0 `[66,0; 69,0]` |

**Nhận xét:** QEM giữ hình dạng tổng thể tới điểm gãy khoảng 200 đến 300 mặt trên `big_ben` (còn 98,58% đến 99,56% diện tích; thời gian tính $`\mathrm{Vis}`$ giảm từ 15,36 ms xuống 6,07 ms, tức 2,5 lần) và khoảng 600 đến 1.000 mặt trên `mbs` (còn 94,48% đến 96,89% diện tích; thời gian giảm 2,5 đến 4,2 lần). Khi ép xuống 348 mặt trên `mbs`, diện tích hụt 11,0%, và ở 200 mặt hụt 15,6%. $`k_{95\%}`$ giảm theo số mặt (147,5 xuống 67,0) một phần vì mesh nhỏ đi và mất chi tiết, nên không đọc đó là bài toán dễ hơn.

## 7. Hạn chế của tầng hình học và hướng ghép nối

* **Kiểm tra visibility tại trọng tâm mặt:** một mặt tam giác rất lớn sau giản lược quá mạnh có thể nhìn thấy ở trọng tâm nhưng bị che ở một góc đỉnh. Giữ kích thước mặt vừa phải (600 đến 2.500 mặt) hạn chế sai số rời rạc này.
* **Winding number cần pháp tuyến hướng ra và mesh gần kín:** trên `mbs_3k` (325 cạnh biên, 48 cạnh non-manifold) chỉ 86,95% điểm lệch 5 cm vào trong được nhận là trong, nên ứng viên vẫn có thể rơi vào bên trong ở những chỗ mesh hở. Một phần các điểm còn lại nằm sau các vách hai mặt ở ngoài khối, nơi "phía sau" đúng là ở ngoài. Trên `solarPlant` (tấm mỏng) phép thử gần như không có tác dụng.
* **Khả thi do routing quyết định:** với lưới voxel 2,0 m và bán kính an toàn 0,4 m, bán kính hiệu dụng là $`0{,}4 + \tfrac{\sqrt{3}}{2} \cdot 2{,}0 \approx 2{,}1`$ m, lớn hơn nhiều so với `clearance` 0,4 m và $`d_{\min} = 1`$ m của camera. Suy ra từ công thức (chưa đo riêng), viewpoint cách bề mặt từ 1 đến 2,1 m sẽ bị lưới voxel loại, nên tập ứng viên không tận dụng được tầm gần của camera; độ phân giải lưới là quyết định của `routing/`.
* **Độ phủ bị giới hạn bởi khả năng chứng minh tối ưu của ILP:** trên `mbs_3k`, độ phủ được còn tăng khi thêm ứng viên (mục 6.4), nhưng ILP không còn chứng minh tối ưu đủ 10/10 seed tuning trong 10 s từ $`\rho = 0{,}3`$. Bốn mesh vẫn dùng chung cho tuning và báo cáo, chỉ tách seed.
* **Mesh `mbs_3k.stl` không dựng lại được từ repo:** còn 48 cạnh non-manifold và 325 cạnh biên; QEM không có điều kiện liên kết nên không bảo đảm topology.
* **`make_face_sampler` trả về $`0 \le k \le n`$ hàng:** $`k < n`$ chỉ nghĩa là không tìm thêm được sau 30 vòng, không chứng minh mặt không thể phủ. Bên gọi (Bircher) phải xử lý số hàng ít hơn và báo mặt $`k = 0`$ là chưa phủ, không loại khỏi mục tiêu.
* **Chưa ghép chi phí đường bay ở bước sinh mẫu:** `geometry/` đánh giá chất lượng ứng viên qua $`A_{\mathrm{cov}}`$ và $`k_{95\%}`$; tác động lên độ dài tour cuối cùng sẽ được đo khi chạy runner tích hợp của TV4 cùng `setcover/`, `routing/`, `tsp/` và `bircher/`.

## 8. Tài liệu tham khảo của phần này

* Bircher, A., Alexis, K., Burri, M., Oettershagen, P., Omari, S., Mantel, T., & Siegwart, R. (2015). Structural inspection path planning via iterative viewpoint resampling with application to aerial robotics. *IEEE ICRA 2015*, pp. 6423–6430.
* Bircher, A. et al. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization for aerial robots. *Autonomous Robots*, 40(6), 1059–1078.
* Feng, C., Li, H., Zhang, M., Chen, X., Zhou, B., & Shen, S. (2024). FC-Planner: A skeleton-guided planning framework for fast aerial coverage of complex 3D scenes. *IEEE ICRA 2024* (arXiv:2309.13882).
* Möller, T., & Trumbore, B. (1997). Fast, minimum storage ray-triangle intersection. *Journal of Graphics Tools*, 2(1), 21–28.
* MacDonald, J. D., & Booth, K. S. (1990). Heuristics for ray tracing using space subdivision. *The Visual Computer*, 6(3), 153–166.
* Garland, M., & Heckbert, P. S. (1997). Surface simplification using quadric error metrics. *ACM SIGGRAPH 1997*, pp. 209–216.
* Chvátal, V. (1979). A greedy heuristic for the set-covering problem. *Mathematics of Operations Research*, 4(3), 233–235.
